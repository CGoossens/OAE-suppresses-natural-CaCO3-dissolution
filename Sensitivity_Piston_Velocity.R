
# ============================================================
# SENSITIVITY ANALYSIS: AIR-SEA GAS TRANSFER VELOCITY
# Run AFTER the original Shelf_Model_Update.R script
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(rootSolve)

# 1. SENSITIVITY SETTINGS -------------------------------------

k_values <- c(10, 6, 3)
depth_sens <- seq(50, 200, by = 10)
res_time <- c(1, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130,
              140, 150, 160, 170, 180, 190, 200)
# 2. RUN MODEL ------------------------------------------------

results_k <- data.frame()

for (k_i in k_values) {
  for (depth_i in depth_sens) {
    
    V <- A * depth_i
    
    for (res_i in res_time_sens) {
      
      parameters <- c(
        OAE       = R_OAE / (V * rho),
        k_0       = k_0,
        k_pv      = k_i,
        AT_ocean  = AT_ocean,
        DIC_ocean = DIC_ocean,
        D         = 1 / res_i,
        depth     = depth_i,
        pCO2_atm  = pCO2_atm
      )
      
      # Scenario 1: Natural shelf, no OAE
      SS1 <- steady(
        y = state.ini,
        func = shelf.box,
        parms = c(parameters, scenario = 1),
        rtol = 1e-10,
        atol = 1e-12
      )
      
      # Scenario 3: OAE without dissolution feedback
      SS3 <- steady(
        y = state.ini,
        func = shelf.box,
        parms = c(parameters, scenario = 3),
        rtol = 1e-10,
        atol = 1e-12
      )
      
      # Scenario 4: OAE with dissolution feedback
      SS4 <- steady(
        y = state.ini,
        func = shelf.box,
        parms = c(parameters, scenario = 4),
        rtol = 1e-10,
        atol = 1e-12
      )
      
      # CDR loss due to dissolution feedback
      E_atmloss_CD <- 1 - (
        (SS4$E_atm - SS1$E_atm) /
          (SS3$E_atm - SS1$E_atm)
      )
      
      # CDR loss due to incomplete air-sea equilibration
      # Same definition as original model
      E_atmloss_AS <- 1 - (
        (SS3$E_atm - SS1$E_atm) /
          CDR_max_flux
      )
      
      # Store results
      results_k <- rbind(
        results_k,
        data.frame(
          k = k_i,
          depth = depth_i,
          residence_time = res_i,
          E_atmloss_CD = E_atmloss_CD,
          E_atmloss_AS = E_atmloss_AS
        )
      )
    }
  }
}

# 3. PREPARE DATA FOR PLOTTING -------------------------------

plot_k <- results_k %>%
  pivot_longer(
    cols = c(E_atmloss_CD, E_atmloss_AS),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  mutate(
    k = factor(
      k,
      levels = c(10, 6, 3),
      labels = c(
        "k = 10 m d\u207B\u00B9",
        "k = 6 m d\u207B\u00B9",
        "k = 3 m d\u207B\u00B9"
      )
    ),
    Metric = factor(
      Metric,
      levels = c("E_atmloss_CD", "E_atmloss_AS"),
      labels = c(
        "\u03B5[CDF]",
        "\u03B5[ASE]"
      )
    )
  )

# 4. PLOT ----------------------------------------------------

p_k <- ggplot(
  plot_k,
  aes(
    x = residence_time,
    y = Value,
    colour = depth,
    group = depth
  )
) +
  geom_line(linewidth = 0.8) +
  
  facet_grid(
    Metric ~ k,
    scales = "free_y",
    labeller = labeller(Metric = label_parsed)
  ) +
  scale_colour_viridis_c(
    option = "viridis",
    name = "Depth (m)",
    limits = c(50, 200),
    breaks = c(50, 200),
    guide = guide_colorbar(reverse = TRUE)
  ) +
  
  scale_x_continuous(
    breaks = seq(0, 200, by = 50)
  ) +
  
  labs(
    x = "Residence time (d)",
    y = NULL
  ) +
  
  coord_cartesian(xlim = c(0, 200)) +
  
  theme_minimal() +
  theme(
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14, color = "black"),
    strip.text = element_text(
      size = 12,
      color = "black",
      face = "bold"
    ),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.5
    ),
    legend.position = "right",
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14)
  )

print(p_k)

# 5. SAVE ----------------------------------------------------

ggsave(
  "Shelf_Model_Sensitivity_k.png",
  p_k,
  width = 7.5,
  height = 4,
  dpi = 600,
  bg = "white"
)

write.csv(
  results_k,
  "Shelf_Model_Sensitivity_k.csv",
  row.names = FALSE
)
