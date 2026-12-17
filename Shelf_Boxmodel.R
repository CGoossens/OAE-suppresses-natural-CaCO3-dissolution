#######################################################
### Ocean alkalinity enhancement suppresses natural ###
###     carbonate dissolution in shelf sediments    ###
#######################################################
### Goossens, C., Meysman, F. J. R., O'Reilly, K.,  ###
###        Law, C. S., & van de Velde, S. J.        ###
#######################################################
###           Shelf boxmodel OAE feedback           ###
#######################################################

pkgs <- c("deSolve", "seacarb", "rootSolve", "purrr", "ggplot2",
          "AquaEnv", "tidyr", "dplyr", "ggnewscale")
lapply(pkgs, library, character.only = TRUE)

### Scenarios

# S1 - Natural shelf with CaCO3 dissolution and no OAE (kinetics-controlled equilibration)
# S2 - Natural shelf with CaCO3 dissolution and fully equilibrated OAE --> calculated afterwards from S3 and S1
# S3 - Natural shelf with CaCO3 dissolution and OAE (kinetics-controlled equilibration)
# S4 - Natural shelf with CaCO3 dissolution and OAE + feedback (kinetics-controlled equilibration)
# S5 - Natural shelf without CaCO3 dissolution and with OAE (kinetics- controlled equilibration)
#       --> S5 used to prepare Fig. 2A of the manuscript      

### Parameters

# Units of Mass = mol; Space = m; Time = d

S            <- 32                                                              # PSU
TC           <- 15                                                              # Celcius
rho          <- as.numeric(rho(S = S, T = TC, P = 0))                           # Density (kg m-3)  
k_0          <- K0(S = S, T = TC, P = 0)                                        # Solubility constant CO2 (mol kg-1 atm-1)
k_pv         <- 10                                                              # Piston velocity (m d-1)
A            <- 10000 * 2000                                                    # Based roughly on Laurent et al. (2026) (m-2)
AT_ocean     <- 0.002300                                                        # mol kg-1
pCO2_atm     <- 420                                                             # µatm
R_OAE        <- 1.29 * 3600 * 24                                                # AT addition rate (mol d-1; based on Laurent et al. (2026))
eta          <- 0.87                                                            # dDIC/dAT under infinite equilibration scenario (calculation below model)
DIC_ocean <- carb(flag = 24, var1 = pCO2_atm, var2 = AT_ocean,                  # DIC open ocean
                  S = S, T = TC, P = 0)$DIC
omega_ref <- carb(flag = 15, var1 = AT_ocean, var2 = DIC_ocean,                 # Reference saturation state
                  S = S, T = TC, P = 0)$OmegaAragonite                                                   
                  
R_CD_ref  <- (14.5 - 3.3 * omega_ref) / 1000                                    # Reference dissolution rate (mol m-2 d-1)
CDR_max_flux <- eta * R_OAE / A                                                 # Theoretical max flux

### Initial state

state.ini <- c(
  TA  = AT_ocean,
  DIC = DIC_ocean
)

### Shelf model

shelf.box <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    
    # Carbonate system
    om    <- carb(flag = 15, var1 = TA, var2 = DIC, S = S, T = TC, P = 0)
    Omega <- om$OmegaAragonite
    pCO2_sw <- om$pCO2
    
    # Cross-shelf exchange
    water.TA  <- D * (AT_ocean  - TA)
    water.DIC <- D * (DIC_ocean - DIC)
    
    # Air-sea CO2 exchange
    FCO2    <- k_0 * k_pv * (pCO2_atm - pCO2_sw) * 10^-6
    atm.DIC <- FCO2 / depth
    E_atm <- FCO2 * rho
    
    # Total transport TA
    tran.TA  <- water.TA
    tran.DIC <- water.DIC + atm.DIC
    
    # OAE and dissolution
    if (scenario == 1) {                                                        # S1
      OAE_eff  <- 0
      R_CD     <- R_CD_ref}
    else if (scenario == 3) {                                                   # S3
      OAE_eff  <- OAE
      R_CD     <- R_CD_ref}
    else if (scenario == 4) {                                                   # S4
      OAE_eff  <- OAE
      R_CD     <- (14.5 - 3.3 * Omega) / 1000}
    else if (scenario == 5) {                                                   # S5
      OAE_eff  <- OAE
      R_CD     <- 0}
    
    # Convert sediment fluxes to concentration changes
    TA.dis  <- 2 * R_CD / (depth * rho)
    DIC.dis <- R_CD / (depth * rho)
    
    # Differential equations
    dTA.dt  <- tran.TA + TA.dis + OAE_eff
    dDIC.dt <- (tran.DIC + DIC.dis)
    
    return(list(
      c(dTA.dt, dDIC.dt),
      TA_dis  = TA.dis,
      DIC_dis = DIC.dis,
      Omega_A = Omega,
      pCO2_sw = pCO2_sw,
      OAE     = OAE_eff,
      R_CD    = R_CD,
      E_atm   = E_atm
    ))
  })
}

### Depth and residence-time ranges

depth_values <- seq(50, 200, length.out = 16)                                   # For realistic scenarios (delta_TA <100 umol kg-1)
depth_values <- seq(10, 200, length.out = 20)                                   # For full depth range of shelf (map figures)
res_time <- seq(1, 200, length.out = 201)                                       # For realistic scenarios (delta_TA <100 umol kg-1)
res_time <- c(1, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130,        # For shelf map figures
              140, 150, 160, 170, 180, 190, 200)
D_values <- 1 / res_time

### Run model

results <- data.frame()
for (depth_i in depth_values) {
  V <- A * depth_i
  for (D_i in D_values) {
    parameters <- c(
      OAE       = R_OAE / (V * rho),
      k_0       = k_0,
      k_pv      = k_pv,
      AT_ocean  = AT_ocean,
      DIC_ocean = DIC_ocean,
      D         = D_i,
      depth     = depth_i,
      pCO2_atm  = pCO2_atm
    )
    
    SS1 <- steady(y = state.ini, func = shelf.box,
                  parms = c(parameters, scenario = 1),
                  rtol = 1e-10, atol = 1e-12)
    
    SS3 <- steady(y = state.ini, func = shelf.box,
                  parms = c(parameters, scenario = 3),
                  rtol = 1e-10, atol = 1e-12)
    
    SS4 <- steady(y = state.ini, func = shelf.box,
                  parms = c(parameters, scenario = 4),
                  rtol = 1e-10, atol = 1e-12)
    
    SS5 <- steady(y = state.ini, func = shelf.box,
                  parms = c(parameters, scenario = 5),
                  rtol = 1e-10, atol = 1e-12)
    
    # For S2 (equilibrated OAE, rest normal):
    # S3 and S1 have same natural dissolution, so difference gives TA from OAE
    
    delta_TA_OAE <- (SS3$y["TA"] - SS1$y["TA"])
    
    # Total TA of S2
    TA_S2 <- SS3$y["TA"]
    
    # Total DIC S2
    DIC_S2 <- (SS1$y["DIC"] + eta * delta_TA_OAE)
    
    # Other parameters of S2
    carb_S2 <- carb(flag = 15, var1 = TA_S2, var2 = DIC_S2,
                    S = S, T = TC, P = 0)
    pCO2_S2 <- carb_S2$pCO2
    Omega_S2 <- carb_S2$OmegaAragonite
    
    # Atmospheric uptake in S2:
    # natural CD + maximum OAE CDR
    E_atm_S2 <- (SS1$E_atm + CDR_max_flux)
    
    # CDR loss dissolution feedback
    E_atmloss_CD <- 1-((SS4$E_atm-SS1$E_atm)/(SS3$E_atm-SS1$E_atm))
    
    # CDR loss incomplete air-sea exchange
    E_atmloss_AS <- 1-((SS3$E_atm-SS1$E_atm)/(E_atm_S2-SS1$E_atm))
    
    # Store results
    results <- rbind(
      results,
      data.frame(
        depth = depth_i,
        residence_time = 1 / D_i,
        
        TA_S1 = SS1$y["TA"],
        TA_S2 = TA_S2,
        TA_S3 = SS3$y["TA"],
        TA_S4 = SS4$y["TA"],
        TA_S5 = SS5$y["TA"],
        
        delta_TA_OAE = delta_TA_OAE,
        
        DIC_S1 = SS1$y["DIC"],
        DIC_S2 = DIC_S2,
        DIC_S3 = SS3$y["DIC"],
        DIC_S4 = SS4$y["DIC"],
        
        pCO2_S1 = SS1$pCO2_sw,
        pCO2_S2 = pCO2_S2,
        pCO2_S3 = SS3$pCO2_sw,
        pCO2_S4 = SS4$pCO2_sw,
        
        E_atm_S1 = SS1$E_atm,
        E_atm_S2 = E_atm_S2,
        E_atm_S3 = SS3$E_atm,
        E_atm_S4 = SS4$E_atm,
        
        R_CD_S1 = SS1$R_CD,
        R_CD_S2 = R_CD_ref,
        R_CD_S3 = SS3$R_CD,
        R_CD_S4 = SS4$R_CD,
        
        Omega_S1 = SS1$Omega_A,
        Omega_S2 = Omega_S2,
        Omega_S3 = SS3$Omega_A,
        Omega_S4 = SS4$Omega_A,
        
        E_atmloss_CD = E_atmloss_CD,
        E_atmloss_AS = E_atmloss_AS))
  }
}

# CDR loss CD/AE ----

(CDR_loss_CD <- ggplot(results, aes(x = residence_time, y = E_atmloss_CD, color = depth, group = depth)) +
   geom_line(linewidth = 0.8) +
   scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
   scale_y_continuous(breaks = seq(0, 0.1, by = 0.02)) +
   labs(x = "Residence time (d)", y = expression(paste(ε[CDF])), color = "Depth (m)") +
   coord_cartesian(ylim = c(0, 0.1), xlim = c(0, 200)) +
   theme_minimal() +
   theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
         axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
         panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
         panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
         legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "CDR_loss_CD.png", plot = CDR_loss_CD, width = 3.95, height = 2.5, units = "in", dpi = 600)

(CDR_loss_AS <- ggplot(results, aes(x = residence_time, y = E_atmloss_AS, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(0, 1, by = 0.2)) +
    labs(x = "Residence time (d)", y = expression(paste(ε[ASE])), color = "Depth (m)") +
    coord_cartesian(ylim = c(0, 1), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "CDR_loss_AE.png", plot = CDR_loss_AS, width = 3.95, height = 2.5, units = "in", dpi = 600)

# epsilon as function of enclosedness ----

results <- results %>%
  mutate(
    enclosedness = residence_time / depth
  )

(E_CDF_enclosedness <- ggplot(results, aes(x = enclosedness, y = E_atmloss_CD)) +
    geom_line(linewidth = 1, color = "#005b96") +
    labs(
      x = expression(paste(Enclosedness, " (d", " m"^-1, ")")),
      y = expression(paste(ε[CDF]))
    ) +
    scale_x_continuous(
      limits = c(0, 20),
      breaks = seq(0, 20, by = 5)
    ) +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.2)
    ) +
    theme_minimal() +
    theme(
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, color = "black"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.5
      )
    ))

ggsave(filename = "CDR_loss_enclosedness_CDF.png", plot = E_CDF_enclosedness, width = 3, height = 2.5, units = "in", dpi = 600)

(E_ASE_enclosedness <- ggplot(results, aes(x = enclosedness, y = E_atmloss_AS)) +
    geom_line(linewidth = 1, color = "orange") +
    labs(
      x = expression(paste(Enclosedness, " (d", " m"^-1, ")")),
      y = expression(paste(ε[ASE]))
    ) +
    scale_x_continuous(
      limits = c(0, 20),
      breaks = seq(0, 20, by = 5)
    ) +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.2)
    ) +
    theme_minimal() +
    theme(
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, color = "black"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.5
      )
    ))

ggsave(filename = "CDR_loss_enclosedness_ASE.png", plot = E_ASE_enclosedness, width = 3, height = 2.5, units = "in", dpi = 600)

(E_ASE_CD_enclosedness <- ggplot(results, aes(x = enclosedness)) +
    geom_line(aes(y = E_atmloss_AS, color = "ASE"), linewidth = 1) +
    geom_line(aes(y = E_atmloss_CD, color = "CDF"), linewidth = 1) +
    scale_color_manual(name = NULL, values = c("ASE" = "orange", "CDF" = "#005b96"),
                       labels = c("ASE" = "ASE", "CD" = "CDF")) +
    labs(
      x = expression(paste(Enclosedness, " (d", " m"^-1, ")")),
      y = expression(paste(epsilon))
    ) +
    scale_x_continuous(limits = c(0, 20), breaks = seq(0, 20, by = 5)) +
    scale_y_continuous( limits = c(0, 1), breaks = seq(0, 1, by = 0.2)) +
    theme_minimal() +
    theme(
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, color = "black"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.5
      ),
      legend.position = "right",
      legend.text = element_text(size = 11),
      legend.title = element_text(size = 12)
    ))

ggsave(filename = "CDR_loss_enclosedness_ASE_CDF.png", plot = E_ASE_CD_enclosedness, width = 3.45, height = 2.5, units = "in", dpi = 600)

write_xlsx(results, "model_output.xlsx")

# pCO2 ----

(pCO2_S1 <- ggplot(results, aes(x = residence_time, y = pCO2_S1, color = depth, group = depth)) +
   geom_line(linewidth = 0.8) +
   scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(10, 200), breaks = c(10, 200), guide = guide_colorbar(reverse = TRUE)) +
   scale_y_continuous(breaks = seq(380, 420, by = 10)) +
   labs(x = "Residence time (d)", y = expression(pCO[2] ~ "(µatm)")) +
   coord_cartesian(ylim = c(375, 420), xlim = c(0, 200)) +
   theme_minimal() +
   theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
         axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
         panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
         panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
         legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "pCO2_S1.png", plot = pCO2_S1, width = 3.95, height = 2.5, units = "in", dpi = 600)


(pCO2_S2 <- ggplot(results, aes(x = residence_time, y = pCO2_S2, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(380, 420, by = 10)) +
    labs(x = "Residence time (d)", y = expression(pCO[2] ~ "(µatm): S2")) +
    coord_cartesian(ylim = c(375, 420), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "pCO2_S2.png", plot = pCO2_S2, width = 3.95, height = 2.5, units = "in", dpi = 600)

(pCO2_S3 <- ggplot(results, aes(x = residence_time, y = pCO2_S3, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(380, 420, by = 10)) +
    labs(x = "Residence time (d)", y = expression(pCO[2] ~ "(µatm): S3")) +
    coord_cartesian(ylim = c(375, 420), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "pCO2_S3.png", plot = pCO2_S3, width = 3.95, height = 2.5, units = "in", dpi = 600)

(pCO2_S4 <- ggplot(results, aes(x = residence_time, y = pCO2_S4, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(380, 420, by = 10)) +
    labs(x = "Residence time (d)", y = expression(pCO[2] ~ "(µatm): S4")) +
    coord_cartesian(ylim = c(375, 420), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "pCO2_S4.png", plot = pCO2_S4, width = 3.95, height = 2.5, units = "in", dpi = 600)

# E_atm ----

(E_atm_S1 <- ggplot(results, aes(x = residence_time, y = E_atm_S1*1000, color = depth, group = depth)) +
   geom_line(linewidth = 0.8) +
   scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
   scale_y_continuous(breaks = seq(0, 16, by = 4)) +
   labs(x = "Residence time (d)", y = expression(paste(E[atm], " (mmol", " m"^-2, " d"^-1, ")"))) +
   coord_cartesian(ylim = c(0, 17), xlim = c(0, 200)) +
   theme_minimal() +
   theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
         axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
         panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
         panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
         legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "E_atm_S1.png", plot = E_atm_S1, width = 3.95, height = 2.5, units = "in", dpi = 600)


(E_atm_S2 <- ggplot(results, aes(x = residence_time, y = E_atm_S2*1000, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(0, 16, by = 4)) +
    labs(x = "Residence time (d)", y = expression(paste(E[atm], " (mmol", " m"^-2, " d"^-1, "): S2"))) +
    coord_cartesian(ylim = c(0, 17), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "E_atm_S2.png", plot = E_atm_S2, width = 3.95, height = 2.5, units = "in", dpi = 600)

(E_atm_S3 <- ggplot(results, aes(x = residence_time, y = E_atm_S3*1000, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(0, 16, by = 4)) +
    labs(x = "Residence time (d)", y = expression(paste(E[atm], " (mmol", " m"^-2, " d"^-1, "): S3"))) +
    coord_cartesian(ylim = c(0, 17), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "E_atm_S3.png", plot = E_atm_S3, width = 3.95, height = 2.5, units = "in", dpi = 600)

(E_atm_S4 <- ggplot(results, aes(x = residence_time, y = E_atm_S4*1000, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(0, 16, by = 4)) +
    labs(x = "Residence time (d)", y = expression(paste(E[atm], " (mmol", " m"^-2, " d"^-1, "): S4"))) +
    coord_cartesian(ylim = c(0, 17), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "E_atm_S4.png", plot = E_atm_S4, width = 3.95, height = 2.5, units = "in", dpi = 600)

# Eatm manuscript

results_long <- results %>%
  select(residence_time, depth, E_atm_S3, E_atm_S4) %>%
  pivot_longer(
    cols = c(E_atm_S3, E_atm_S4),
    names_to = "Scenario",
    values_to = "CO2"
  )

depth_show <- seq(50, 200, length.out = 4)

(CO2_OAE <- ggplot(results_long %>% dplyr::filter(depth %in% depth_show),
                   aes(x = residence_time, y = CO2 * 1e3, color = depth, linetype = Scenario,
                       group = interaction(depth, Scenario))) +
    geom_line(linewidth = 0.8) +
    scale_linetype_manual(values = c("E_atm_S3" = "dotted", "E_atm_S4" = "solid"),
                          labels = c("No Feedback", "Feedback")) +
    labs(x = "Residence time (d)", y = expression(paste(E[atm], " (mmol", " m"^-2, " d"^-1, ")")),
         linetype = "Scenario") +
    scale_y_continuous(breaks = seq(0, 8, by = 2)) +
    coord_cartesian(ylim = c(0, 8), xlim = c(0, 200)) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)") +
    theme_minimal() +
    theme(
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, color = "black"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      legend.position = "right",
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14)
    ))

ggsave(filename = "CO2_OAE.png", plot = CO2_OAE, width = 4.35, height = 2.5, units = "in", dpi = 600)

# R_CD ----

(R_CD_S1 <- ggplot(results, aes(x = residence_time, y = R_CD_S1*1000, color = depth, group = depth)) +
   geom_line(linewidth = 0.8) +
   scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
   scale_y_continuous(breaks = seq(6.2, 7, by = 0.2)) +
   labs(x = "Residence time (d)", y = expression(paste(R[CD], " (mmol", " m"^-2, " d"^-1, ")"))) +
   coord_cartesian(ylim = c(6.2, 7), xlim = c(0, 200)) +
   theme_minimal() +
   theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
         axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
         panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
         panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
         legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "R_CD_S1.png", plot = R_CD_S1, width = 3.95, height = 2.5, units = "in", dpi = 600)

(R_CD_S2 <- ggplot(results, aes(x = residence_time, y = R_CD_S2*1000, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(6.2, 7, by = 0.2)) +
    labs(x = "Residence time (d)", y = expression(paste(R[CD], " (mmol", " m"^-2, " d"^-1, "): S4"))) +
    coord_cartesian(ylim = c(6.2, 7), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "R_CD_S2.png", plot = R_CD_S2, width = 3.95, height = 2.5, units = "in", dpi = 600)

(R_CD_S3 <- ggplot(results, aes(x = residence_time, y = R_CD_S3*1000, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(6.2, 7, by = 0.2)) +
    labs(x = "Residence time (d)", y = expression(paste(R[CD], " (mmol", " m"^-2, " d"^-1, "): S4"))) +
    coord_cartesian(ylim = c(6.2, 7), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "R_CD_S3.png", plot = R_CD_S3, width = 3.95, height = 2.5, units = "in", dpi = 600)

(R_CD_S4 <- ggplot(results, aes(x = residence_time, y = R_CD_S4*1000, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(6.2, 7, by = 0.2)) +
    labs(x = "Residence time (d)", y = expression(paste(R[CD], " (mmol", " m"^-2, " d"^-1, "): S4"))) +
    coord_cartesian(ylim = c(6.2, 7), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "R_CD_S4.png", plot = R_CD_S4, width = 3.95, height = 2.5, units = "in", dpi = 600)

# TA increase ----

(TA_S1 <- ggplot(results, aes(x = residence_time, y = TA_S1*1000000, color = depth, group = depth)) +
   geom_line(linewidth = 0.8) +
   scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
   scale_y_continuous(breaks = seq(2300, 2380, by = 20)) +
   labs(x = "Residence time (d)", y = expression(paste(A[T], " (µmol", " kg"^-1, ")"))) +
   coord_cartesian(ylim = c(2300, 2380), xlim = c(0, 200)) +
   theme_minimal() +
   theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
         axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
         panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
         panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
         legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "TA_S1.png", plot = TA_S1, width = 3.95, height = 2.5, units = "in", dpi = 600)

(TA_S2 <- ggplot(results, aes(x = residence_time, y = TA_S2*1000000, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(2300, 2380, by = 20)) +
    labs(x = "Residence time (d)", y = expression(paste(A[T], " (µmol", " kg"^-1, ")"))) +
    coord_cartesian(ylim = c(2300, 2380), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "TA_S2.png", plot = TA_S2, width = 3.95, height = 2.5, units = "in", dpi = 600)

(TA_S3 <- ggplot(results, aes(x = residence_time, y = TA_S3*1000000, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(2300, 2380, by = 20)) +
    labs(x = "Residence time (d)", y = expression(paste(A[T], " (µmol", " kg"^-1, ")"))) +
    coord_cartesian(ylim = c(2300, 2380), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "TA_S3.png", plot = TA_S3, width = 3.95, height = 2.5, units = "in", dpi = 600)

(TA_S4 <- ggplot(results, aes(x = residence_time, y = TA_S4*1000000, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(2300, 2380, by = 20)) +
    labs(x = "Residence time (d)", y = expression(paste(A[T], " (µmol", " kg"^-1, ")"))) +
    coord_cartesian(ylim = c(2300, 2380), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "TA_S4.png", plot = TA_S4, width = 3.95, height = 2.5, units = "in", dpi = 600)

(TA_S5 <- ggplot(results, aes(x = residence_time, y = TA_S5*1000000, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(2300, 2380, by = 20)) +
    labs(x = "Residence time (d)", y = expression(paste(A[T], " (µmol", " kg"^-1, ")"))) +
    coord_cartesian(ylim = c(2300, 2380), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "TA_S5.png", plot = TA_S5, width = 3.95, height = 2.5, units = "in", dpi = 600)

# TA increase manuscript

results_long <- results %>%
  select(residence_time, depth, TA_S3, TA_S4) %>%
  pivot_longer(
    cols = c(TA_S3, TA_S4),
    names_to = "Scenario",
    values_to = "TA"
  )

depth_show <- seq(50, 200, length.out = 4)

(TA_OAE <- ggplot(results_long %>% dplyr::filter(depth %in% depth_show),
                  aes(x = residence_time, y = TA * 1e6, color = factor(depth),
                      linetype = Scenario, group = interaction(depth, Scenario))) +
    geom_line(linewidth = 1) +
    scale_color_viridis_d(option = "viridis") +
    scale_linetype_manual(
      values = c("TA_S3" = "dotted",
                 "TA_S4" = "solid"),
      labels = c("Feedback", "No feedback")) +
    labs(
      x = "Residence time (d)",
      y = expression(paste(A[T], " (µmol ", "kg"^-1, ")")),
      color = "Depth (m)",
      linetype = "Scenario"
    ) +
    coord_cartesian(ylim = c(2300, 2380), xlim = c(0, 200)) +
    theme_minimal() +
    theme(
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, color = "black"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),
      legend.position = "right",
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14)
    ))

ggsave(filename = "TA_OAE.png", plot = TA_OAE, width = 4.6, height = 2.5, units = "in", dpi = 600)

# DIC increase ----

(DIC_S1 <- ggplot(results, aes(x = residence_time, y = DIC_S1*1000000, color = depth, group = depth)) +
   geom_line(linewidth = 0.8) +
   scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
   scale_y_continuous(breaks = seq(2100, 2180, by = 20)) +
   labs(x = "Residence time (d)", y = expression(paste(DIC, " (µmol", " kg"^-1, ")"))) +
   coord_cartesian(ylim = c(2100, 2180), xlim = c(0, 200)) +
   theme_minimal() +
   theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
         axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
         panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
         panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
         legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "DIC_S1.png", plot = DIC_S1, width = 3.95, height = 2.5, units = "in", dpi = 600)

(DIC_S2 <- ggplot(results, aes(x = residence_time, y = DIC_S2*1000000, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(2100, 2180, by = 20)) +
    labs(x = "Residence time (d)", y = expression(paste(DIC, " (µmol", " kg"^-1, ")"))) +
    coord_cartesian(ylim = c(2100, 2180), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "DIC_S2.png", plot = DIC_S2, width = 3.95, height = 2.5, units = "in", dpi = 600)

(DIC_S3 <- ggplot(results, aes(x = residence_time, y = DIC_S3*1000000, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(2100, 2180, by = 20)) +
    labs(x = "Residence time (d)", y = expression(paste(DIC, " (µmol", " kg"^-1, ")"))) +
    coord_cartesian(ylim = c(2100, 2180), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "DIC_S3.png", plot = DIC_S3, width = 3.95, height = 2.5, units = "in", dpi = 600)

(DIC_S4 <- ggplot(results, aes(x = residence_time, y = DIC_S4*1000000, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(2100, 2180, by = 20)) +
    labs(x = "Residence time (d)", y = expression(paste(DIC, " (µmol", " kg"^-1, ")"))) +
    coord_cartesian(ylim = c(2100, 2180), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "DIC_S4.png", plot = DIC_S4, width = 3.95, height = 2.5, units = "in", dpi = 600)

# Sat state omega

(Omega_S1 <- ggplot(results, aes(x = residence_time, y = Omega_S1, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(2.25, 2.65, by = 0.1)) +
    labs(x = "Residence time (d)", y = expression(paste(Ω[ara]))) +
    coord_cartesian(ylim = c(2.25, 2.65), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "Omega_S1.png", plot = Omega_S1, width = 3.95, height = 2.5, units = "in", dpi = 600)

(Omega_S2 <- ggplot(results, aes(x = residence_time, y = Omega_S2, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(2.25, 2.65, by = 0.1)) +
    labs(x = "Residence time (d)", y = expression(paste(Ω[ara]))) +
    coord_cartesian(ylim = c(2.25, 2.65), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "Omega_S2.png", plot = Omega_S2, width = 3.95, height = 2.5, units = "in", dpi = 600)

(Omega_S3 <- ggplot(results, aes(x = residence_time, y = Omega_S3, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(2.25, 2.65, by = 0.1)) +
    labs(x = "Residence time (d)", y = expression(paste(Ω[ara]))) +
    coord_cartesian(ylim = c(2.25, 2.65), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "Omega_S3.png", plot = Omega_S3, width = 3.95, height = 2.5, units = "in", dpi = 600)

(Omega_S4 <- ggplot(results, aes(x = residence_time, y = Omega_S4, color = depth, group = depth)) +
    geom_line(linewidth = 0.8) +
    scale_color_viridis_c(option = "viridis", name = "Depth (m)", limits = c(50, 200), breaks = c(50, 200), guide = guide_colorbar(reverse = TRUE)) +
    scale_y_continuous(breaks = seq(2.25, 2.65, by = 0.1)) +
    labs(x = "Residence time (d)", y = expression(paste(Ω[ara]))) +
    coord_cartesian(ylim = c(2.25, 2.65), xlim = c(0, 200)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          legend.position = "right", legend.text = element_text(size = 12), legend.title = element_text(size = 14, margin = margin(b = 10))))

ggsave(filename = "Omega_S4.png", plot = Omega_S4, width = 3.95, height = 2.5, units = "in", dpi = 600)