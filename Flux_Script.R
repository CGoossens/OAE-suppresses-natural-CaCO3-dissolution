#######################################################
### Ocean alkalinity enhancement suppresses natural ###
###     carbonate dissolution in shelf sediments    ###
#######################################################
### Goossens, C., Meysman, F. J. R., O'Reilly, K.,  ###
###        Law, C. S., & van de Velde, S. J.        ###
#######################################################
###   Script figures manuscript and supplementary   ###
#######################################################

#### Packages ####

packages <- c('readxl', 'tidyverse', 'ggplot2', 'patchwork', 'gridExtra',
              'writexl', 'boot', 'marelac', 'ggpubr', 'dplyr', 'seacarb', 
              'grid', 'respR', 'here', 'scales', 'pracma', 'grid',
              'RColorBrewer', 'viridisLite')
lapply(packages,library,character.only=TRUE)

#### Flux data processing and plots ####

# Sediment fluxes ----

# Additionality experiment

data <- read_xlsx("Goossens_et_al_Dataset.xlsx", sheet = "Fluxes")

main <- data %>%
  filter(Experiment == "Additionality")

select <- main %>%
  group_by(Station, Sediment, Treatment) %>%
  summarise(
    Mean = round(mean(F_O2, na.rm = TRUE), 2),                                  # Choose analyte
    SD = round(sd(F_O2, na.rm = TRUE), 2),                                      # Choose analyte
    .groups = "drop")

(flux_O2 <- ggplot(select, aes(x = Treatment, y = Mean, fill = Sediment)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.5),
             width = 0.4, color = "black", na.rm = TRUE) +
    geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD),
                  position = position_dodge(width = 0.5),
                  width = 0.2, na.rm = TRUE) +
    geom_hline(yintercept = 0, color = "black") +
    labs(x = NULL, 
      y = expression(paste(F[O[2]], " (mmol m"^-2, " d"^-1, ")"))) +
    scale_fill_manual(
      values = c("Coarse" = "#005b96", "Fine" = "orange"),
      breaks = c("Coarse", "Fine"),
      labels = c("#005b96" = "Coarse", "orange" = "Fine")) +
    scale_y_continuous(breaks = seq(-4, 12, length.out = 5),
                       limits = c(-5.2, 13.2)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, color = "black"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),
      legend.position = "right",
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14)))

ggsave("FO2_main.png", plot = flux_O2,
       width = 4.5, height = 2.5, units = "in", dpi = 300)

(flux_AT <- ggplot(select, aes(x = Treatment, y = Mean, fill = Sediment)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.5), 
             width = 0.4, color = "black", na.rm = TRUE) +
    geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD),
                  position = position_dodge(width = 0.5),
                  width = 0.2, na.rm = TRUE) +
    geom_hline(yintercept = 0, color = "black") +
    labs(x = NULL,
      y = expression(paste(F[A[T]], " (mmol m"^-2, " d"^-1, ")"))) +
    scale_fill_manual(
      values = c("Coarse" = "#005b96", "Fine" = "orange"),
      breaks = c("Coarse", "Fine"),
      labels = c("#005b96" = "Coarse", "orange" = "Fine")) +
    scale_y_continuous(breaks = seq(-4, 12, length.out = 5),
                       limits = c(-5.2, 13.2)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, color = "black"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),
      legend.position = "right",
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14)))

ggsave("FAT_main.png", plot = flux_AT,
       width = 4.5, height = 2.5, units = "in", dpi = 300)

(flux_DIC <- ggplot(select, aes(x = Treatment, y = Mean, fill = Sediment)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.5), 
             width = 0.4, color = "black", na.rm = TRUE) +
    geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD),
                  position = position_dodge(width = 0.5),
                  width = 0.2, na.rm = TRUE) +
    geom_hline(yintercept = 0, color = "black") +
    labs(x = NULL,
      y = expression(paste(F[DIC], " (mmol m"^-2, " d"^-1, ")"))) +
    scale_fill_manual(
      values = c("Coarse" = "#005b96", "Fine" = "orange"),
      breaks = c("Coarse", "Fine"),
      labels = c("#005b96" = "Coarse", "orange" = "Fine")) +
    scale_y_continuous(breaks = seq(-4, 12, length.out = 5),
                       limits = c(-5.2, 13.2)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, color = "black"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),
      legend.position = "right",
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14)))

ggsave("FDIC_main.png", plot = flux_DIC,
       width = 4.5, height = 2.5, units = "in", dpi = 300)

(flux_NH4 <- ggplot(select, aes(x = Treatment, y = Mean, fill = Sediment)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.5), 
             width = 0.4, color = "black", na.rm = TRUE) +
    geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD),
                  position = position_dodge(width = 0.5),
                  width = 0.2, na.rm = TRUE) +
    geom_hline(yintercept = 0, color = "black") +
    labs(x = NULL,
      y = expression(paste(F[NH[4]^"+"], " (mmol m"^-2, " d"^-1, ")"))) +
    scale_fill_manual(
      values = c("Coarse" = "#005b96", "Fine" = "orange"),
      breaks = c("Coarse", "Fine"),
      labels = c("#005b96" = "Coarse", "orange" = "Fine")) +
    scale_y_continuous(breaks = seq(-4, 12, length.out = 5),
                       limits = c(-5.2, 13.2)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, color = "black"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),
      legend.position = "right",
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14)))

ggsave("FNH4_main.png", plot = flux_NH4,
       width = 4.5, height = 2.5, units = "in", dpi = 300)

(flux_DSi <- ggplot(select, aes(x = Treatment, y = Mean, fill = Sediment)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.5), 
             width = 0.4, color = "black", na.rm = TRUE) +
    geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD),
                  position = position_dodge(width = 0.5),
                  width = 0.2, na.rm = TRUE) +
    geom_hline(yintercept = 0, color = "black") +
    labs(x = NULL,
      y = expression(paste(F[DSi], " (mmol m"^-2, " d"^-1, ")"))) +
    scale_fill_manual(
      values = c("Coarse" = "#005b96", "Fine" = "orange"),
      breaks = c("Coarse", "Fine"),
      labels = c("#005b96" = "Coarse", "orange" = "Fine")) +
    scale_y_continuous(breaks = seq(-4, 12, length.out = 5),
                       limits = c(-5.2, 13.2)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, color = "black"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),
      legend.position = "right",
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14)))

ggsave("FDSi_main.png", plot = flux_DSi,
       width = 4.5, height = 2.5, units = "in", dpi = 300)

# CaCO3 dissolution rates ----

# Additionality experiment

data <- read_xlsx("Goossens_et_al_Dataset.xlsx", sheet = "Fluxes")

main <- data %>%
  filter(Experiment == "Additionality")

select <- main %>%
  group_by(Station, Sediment, Treatment) %>%
  summarise(Mean = round(mean(F_DIC-0.9*F_O2, na.rm = TRUE), 2),
            SD = round(sd(F_DIC-0.9*F_O2, na.rm = TRUE), 2),
            .groups = "drop")

select <- select %>%
  mutate(Treatment = factor(Treatment, 
                            levels = c("Control", "+200", "+500", "+1000")))

(R_CD <- ggplot(select, aes(x = Treatment, y = Mean, fill = Sediment)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.5), 
             width = 0.4, color = "black", na.rm = TRUE) +
    geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD),
                  position = position_dodge(width = 0.5),
                  width = 0.2, na.rm = TRUE) +
    geom_hline(yintercept = 0, color = "black") +
    labs(x = NULL,
      y = expression(paste(R[CD], " (mmol m"^-2, " d"^-1, ")"))) +
    scale_fill_manual(
      values = c("Coarse" = "#005b96", "Fine" = "orange"),
      breaks = c("Coarse", "Fine"),
      labels = c("#005b96" = "Coarse", "orange" = "Fine")) +
    scale_y_continuous(breaks = seq(-4, 12, length.out = 5),
                       limits = c(-5.2, 13.2)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, color = "black"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),
      legend.position = "right",
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14)))

ggsave("RCD_main.png", plot = R_CD,
       width = 4.5, height = 2.5, units = "in", dpi = 300)

# Alkalinity fluxes versus alkalinity from CaCO3 dissolution ----

data <- read_xlsx("Goossens_et_al_Dataset.xlsx", sheet = "Fluxes")

FAT_11 <- data %>%
  filter(Experiment == "Additionality") %>%
  select(Experiment, Sediment, Treatment, Chamber, F_O2, F_DIC, F_AT) %>%
  mutate(across(c(F_O2, F_DIC, F_AT), ~round(.x, 1)))

FAT_11$Rmin  <- round(FAT_11$F_O2*0.9, 1)
FAT_11$Rdis  <- round(FAT_11$F_DIC - FAT_11$Rmin, 1)
FAT_11$ATdis <- round(FAT_11$Rdis*2, 1)

FAT_11_diff <- FAT_11 %>%
  mutate(diff = ATdis - F_AT) %>%
  group_by(Sediment) %>%
  summarise(
    n = n(),
    mean_diff = mean(diff, na.rm = TRUE),
    sd_diff = sd(diff, na.rm = TRUE),
    .groups = "drop"
  )

FAT_11_diff

(plot_11 <- ggplot(FAT_11, aes(x = F_AT, y = ATdis,
                               fill = Treatment)) +
    geom_point(size = 2, shape = 21, colour = "black") +
    labs(x = expression(
      paste(F[A[T]], " - total (mmol m"^-2, " d"^-1, ")")),
      y = expression(
        paste(F[A[T]], " - ", CaCO[3], " (mmol m"^-2, " d"^-1, ")"))) +
    scale_fill_manual(
      values = c("Control" = "white", "+200" = "lightgrey",
                 "+500" = "darkgrey", "+1000" = "black"),
      breaks = c("Control", "+200", "+500", "+1000")) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    facet_wrap(~ Sediment, nrow = 1) +
    coord_cartesian(xlim = c(-5, 17), ylim = c(-5, 17)) +
    guides(fill = guide_legend(
      override.aes = list(shape = 21, colour = "black"))) +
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
      legend.title = element_text(size = 14),
      strip.text = element_text(size = 13, face = "bold")
    ))

ggsave(filename = "FAT_total_CaCO3_11.png", plot = plot_11,
       width = 6.9, height = 3.5, units = "in", dpi = 600)

# Sediment fluxes as function of CaCO3 saturation state ----

data <- read_xlsx("Goossens_et_al_Dataset.xlsx", sheet = "Raw_data")
data$rho <- as.numeric(rho(S = data$S, T = data$T, P = 0))
data$DIC <- data$DIC/(data$rho/1000)

data$ara <- (carb(flag = 15, var1 = data$AT*1e-6, var2 = data$DIC*1e-6,
  S = data$S, T = data$T, P = 0))$OmegaAragonite

data <- data %>%
  filter(Time == 0) %>%
  filter(!Station %in% "Tapuae Outer")

data <- data %>%
  select(Experiment, Station, Treatment, Chamber, DIC, AT, ara) %>%
  mutate(Treatment = recode(Treatment, "control" = "Control")) %>%
  mutate(Chamber = recode(Chamber, `1` = "C1", `2` = "C2", `3` = "C3"))

# Alkalinity

fluxes <- read_xlsx("Goossens_et_al_Dataset.xlsx", sheet = "Fluxes") %>%
  select(Experiment, Station, Treatment, Chamber, F_AT)

AT_sat <- inner_join(data, fluxes,
                     by = c("Experiment", "Station", "Treatment", "Chamber"))

AT_sat <- AT_sat %>%
  mutate(Sediment = case_when(Station == "Tapuae MR" ~ "Coarse",
                              Station == "Tapuae Mid" ~ "Fine"))

AT_sat <- AT_sat %>%
  filter(Experiment == "Additionality")

(plot_AT_sat <- ggplot(AT_sat, aes(x = ara, y = F_AT, fill = Sediment)) +
    geom_point(shape = 21, size = 3, color = "black") +
    geom_smooth(data = AT_sat %>% filter(Station == "Tapuae MR"),
                method = "lm", se = FALSE, color = "black", linewidth = 0.5) +
    geom_smooth(data = AT_sat %>% filter(Station == "Tapuae Mid"),
                method = "lm", se = FALSE, color = "black", linewidth = 0.5) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
    labs(x = expression(Omega[A]),
         y = expression(paste(F[A[T]], " (mmol m"^-2, " d"^-1, ")"))) +
    scale_fill_manual(values = c("Coarse" = "#005b96", "Fine" = "orange")) +
    scale_x_continuous(limits = c(2, 4.5), expand = expansion(mult = 0.05)) +
    scale_y_continuous(limits = c(-5.5, 15.5)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, color = "black"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),
      legend.position = "right",
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14)))

ggsave(filename = "plot_FAT_ara.png", plot = plot_AT_sat,
       width = 4, height = 2.5, units = "in", dpi = 600)

coarse <- lm(F_AT ~ ara, data = AT_sat %>% filter(Station == "Tapuae MR"))
summary(coarse)

fine <- lm(F_AT ~ ara, data = AT_sat %>% filter(Station == "Tapuae Mid"))
summary(fine)

# DIC

fluxes <- read_xlsx("Goossens_et_al_Dataset.xlsx", sheet = "Fluxes") %>%
  select(Experiment, Station, Treatment, Chamber, F_DIC)

DIC_sat <- inner_join(data, fluxes,
                      by = c("Experiment", "Station", "Treatment", "Chamber"))

DIC_sat <- DIC_sat %>%
  mutate(Sediment = case_when(Station == "Tapuae MR" ~ "Coarse",
                              Station == "Tapuae Mid" ~ "Fine"))

DIC_sat <- DIC_sat %>%
  filter(Experiment == "Additionality")

(plot_DIC_sat <- ggplot(DIC_sat, aes(x = ara, y = F_DIC, fill = Sediment)) +
    geom_point(shape = 21, size = 3, color = "black") +
    geom_smooth(data = DIC_sat %>% filter(Station == "Tapuae MR"),
      method = "lm", se = FALSE, color = "black", linewidth = 0.5) +
    geom_smooth(data = DIC_sat %>% filter(Station == "Tapuae Mid"),
      method = "lm", se = FALSE, color = "black", linewidth = 0.5) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
    labs(x = expression(Omega[A]),
         y = expression(paste(F[DIC], " (mmol m"^-2, " d"^-1, ")"))) +
    scale_fill_manual(values = c("Coarse" = "#005b96", "Fine" = "orange")) +
    scale_x_continuous(limits = c(2, 4.5), expand = expansion(mult = 0.05)) +
    scale_y_continuous(limits = c(-5.5, 15.5)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, color = "black"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),
      legend.position = "right",
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14)))

ggsave(filename = "plot_FDIC_ara.png", plot = plot_DIC_sat,
       width = 4, height = 2.5, units = "in", dpi = 600)

coarse <- lm(F_DIC ~ ara, data = DIC_sat %>% filter(Station == "Tapuae MR"))
summary(coarse)

fine <- lm(F_DIC ~ ara, data = DIC_sat %>% filter(Station == "Tapuae Mid"))
summary(fine)

# R_CD

fluxes <- read_xlsx("Goossens_et_al_Dataset.xlsx", sheet = "Fluxes") %>%
  filter(Experiment == "Additionality") %>%
  select(Experiment, Station, Treatment, Chamber, F_O2, F_DIC, F_AT) %>%
  mutate(across(c(F_O2, F_DIC, F_AT), ~round(.x, 1)))

fluxes$Rmin <- round(fluxes$F_O2*0.9,1)
fluxes$Rdis <- round(fluxes$F_DIC-fluxes$Rmin,1)
fluxes$ATdis <- round(fluxes$Rdis*2,1)

AT_sat <- inner_join(data, fluxes,
                     by = c("Experiment", "Station", "Treatment", "Chamber"))

AT_sat <- AT_sat %>%
  mutate(Sediment = case_when(Station == "Tapuae MR" ~ "Coarse",
                              Station == "Tapuae Mid" ~ "Fine"))

(plot_AT_sat <- ggplot(AT_sat, aes(x = ara, y = Rdis, fill = Sediment)) +
    geom_point(shape = 21, size = 3, color = "black") +
    geom_smooth(data = AT_sat %>% filter(Station == "Tapuae MR"),
      method = "lm", se = FALSE, color = "black", linewidth = 0.5) +
    geom_smooth(data = AT_sat %>% filter(Station == "Tapuae Mid"),
      method = "lm", se = FALSE, color = "black", linewidth = 0.5) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
    labs(x = expression(Omega[A]),
         y = expression(paste(R[CD], " (mmol m"^-2, " d"^-1, ")"))) +
    scale_fill_manual(values = c("Coarse" = "#005b96", "Fine" = "orange")) +
    scale_x_continuous(limits = c(2, 4.5), expand = expansion(mult = 0.05)) +
    scale_y_continuous(limits = c(-5.5, 15.5)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, color = "black"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),
      legend.position = "right",
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14)))

ggsave(filename = "plot_Rdis_ara.png", plot = plot_AT_sat,
       width = 4.5, height = 2.75, units = "in", dpi = 600)

coarse <- lm(Rdis ~ ara, data = AT_sat %>% filter(Station == "Tapuae MR"))
summary(coarse)

fine <- lm(Rdis ~ ara, data = AT_sat %>% filter(Station == "Tapuae Mid"))
summary(fine)

#### Pore-water exchange ####

# Plot data points and initial linear slope ----

PWE <- read_xlsx("Goossens_et_al_Dataset.xlsx", sheet = "Rhodamine_raw")

PWE$color_group <- ifelse(PWE$Station == "Tapuae MR", "#777777", "white")

PWE$Time <- round(PWE$Time/24, 3)

PWE <- PWE %>%                                                                  # Remove outliers
  mutate(Abs = case_when(
      Station == "Tapuae Mid" & Chamber == "C1" & Sample == 1 ~ NA_real_,
      Station == "Tapuae Mid" & Chamber == "C2" & Sample == 1 ~ NA_real_,
      Station == "Tapuae Mid" & Chamber == "C3" & Sample == 1 ~ NA_real_,
      Station == "Tapuae Outer" & Chamber == "C1" & Sample == 2 ~ NA_real_,
      Station == "Tapuae Outer" & Chamber == "C2" & Sample == 2 ~ NA_real_,
      Station == "Tapuae Outer" & Chamber == "C3" & Sample == 1 ~ NA_real_,
      TRUE ~ Abs))

PWE$Station <- factor(PWE$Station,
                      levels = c("Tapuae MR", "Tapuae Mid", "Tapuae Outer"))

PWE_lm <- PWE %>%                                                               # Initial linear slope
  filter(Sample != 6)

(PWE_plot <- ggplot(PWE, aes(x = Time,
                             y = Abs, fill = color_group, color = "black")) + 
    geom_point(size = 2, shape = 21) +
    geom_smooth(data = PWE_lm, aes(color = "black"),
      method = "lm", se = FALSE, linewidth = 0.5) +
    facet_grid(Station ~ Chamber, scales = "free", labeller = labeller(
                 Chamber = function(x) paste("chamber", x))) +
    labs(x = "Time (d)", y = "Absorbance") +
    scale_fill_identity() +
    scale_color_identity() +
    scale_x_continuous(breaks = c(0, 0.4, 0.8, 1.2), limits = c(0, 1.2)) +
    theme(axis.title = element_text(size = 14),
      strip.text = element_text(size = 10),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),
      panel.background = element_rect(fill = NA),  # White facet panels
      panel.grid.major = element_line(color = "grey95", size = 0.5)))

ggsave(filename = "PWE_data.png", plot = PWE_plot,
       width = 4.2, height = 4, units = "in", dpi = 300)

# Exchange model, accounting for adsorption ----

raw <- read_xlsx("Goossens_et_al_Dataset.xlsx", sheet = "Rhodamine_raw")
par <- read_xlsx("Goossens_et_al_Dataset.xlsx", sheet = "Rhodamine_parms")

# Estimate flushing depth H and equilibration time

raw <- raw %>%                                                                  # Remove outliers
  mutate(
    Abs = case_when(
      Station == "Tapuae Mid" & Chamber == "C1" & Sample == 1 ~ NA_real_,
      Station == "Tapuae Mid" & Chamber == "C2" & Sample == 1 ~ NA_real_,
      Station == "Tapuae Mid" & Chamber == "C3" & Sample == 1 ~ NA_real_,
      Station == "Tapuae Outer" & Chamber == "C1" & Sample == 2 ~ NA_real_,
      Station == "Tapuae Outer" & Chamber == "C2" & Sample == 2 ~ NA_real_,
      Station == "Tapuae Outer" & Chamber == "C3" & Sample == 1 ~ NA_real_,
      TRUE ~ Abs
    )
  )

raw$Time <- raw$Time/24
raw$Chamber <- parse_number(as.character(raw$Chamber))
par$Chamber <- parse_number(as.character(par$Chamber))

fit_depth <- function(st, ch) {
  
  p <- par %>%
    filter(Station == st, Chamber == ch)
  
  obs <- raw %>%
    filter(Station == st, Chamber == ch, !is.na(Abs), !is.na(Time))
  
  predict_abs <- function(H) {                                                  # Equations in SI 
    
    V_PW <- p$Porosity * H * p$`Area (m2)` * 1000
    
    M_SP <- (1 - p$Porosity) * H * p$`Area (m2)` * p$`Density (g/cm3)` * 1e6
    
    V_eff <- V_PW + M_SP * p$`Kd (L/g)`
    
    A <- p$`Q (L/d)` / V_eff 
    
    B <- (p$`Q (L/d)` / p$`Volume (L)`) * (1 + p$`Volume (L)` / V_eff)
    
    (A / B) * p$Abs_t0 + (1 - A / B) * p$Abs_t0 * exp(-B * obs$Time)            # Model equation
  }
  
  objective <- function(H) {                                                    # Calculate sum of squared errors (SSE)
    sum((obs$Abs - predict_abs(H))^2)
  }
  
  fit <- optimize(objective, interval = c(0.001, 0.20))                         # Look for H which minimizes SSE
  
  H <- fit$minimum
  
  # Redefine model with fitted H
  
  V_PW <- p$Porosity * H * p$`Area (m2)` * 1000
  
  M_SP <- (1 - p$Porosity) * H * p$`Area (m2)` * p$`Density (g/cm3)` * 1e6
  
  V_eff <- V_PW + M_SP * p$`Kd (L/g)`
  
  B <- (p$`Q (L/d)` / p$`Volume (L)`) * (1 + p$`Volume (L)` / V_eff)
  
  # How much exchange occurred after 1 day (see Discussion manuscipt)?
 
  # First determine absorbance at equilibrium:
  # -> if t = infinity, then exp(-Bt) = 0
  # -> model equation: Abs_eq = (A / B) * Abs_t0
  
  # Total possible absorbance decrease:
  # -> ΔAbs_tot = Abs_t0 - Abs_eq
  # -> ΔAbs_tot = Abs_t0 - (A / B) * Abs_t0 = Abs_t0 * (1 - (A / B))
  
  # Absorbance decrease at any time:
  # -> ΔAbs(t) = Abs_t0 - Abs(t)
  # -> ΔAbs(t) = Abs_t0 - ((A / B) * Abs_t0 + (1 - (A/B)) * Abs_t0 * exp(-Bt)
  #            = Abs_t0 * (1-(A/B)) * (1 - exp(-Bt))
  
  # Percentage of total exchange after 1 day:
  # -> Eq_1d = ΔAbs(t=1)/ΔAbs_tot
  #          = (Abs_t0 * (1-(A/B)) * (1 - exp(-B*1))) / (Abs_t0 * (1 - (A / B)))
  #          = 1 - exp(-B)
  
  tibble(Station = st, Chamber = ch, H_cm = H * 100,
    Eq_1d = 100 * (1 - exp(-B)), RMSE = sqrt(fit$objective / nrow(obs)))
}

(depth_fitted <- purrr::map2_dfr(par$Station, par$Chamber, fit_depth))

depth_summary <- depth_fitted %>%
  group_by(Station) %>%
  summarise(n = n(), H_mean = mean(H_cm, na.rm = TRUE),
    H_sd = sd(H_cm, na.rm = TRUE), Eq_mean = mean(Eq_1d, na.rm = TRUE),
    Eq_sd = sd(Eq_1d, na.rm = TRUE), .groups = "drop")

depth_summary %>%
  mutate(Flushing_depth = sprintf("%.1f ± %.1f cm", H_mean, H_sd),
         Equilibration_1d = sprintf("%.1f ± %.1f %%", Eq_mean, Eq_sd)) %>%
  select(Station, n, Flushing_depth, Equilibration_1d)

# Plot absorbance over time for various flushing depths

stations_show <- c("Tapuae MR", "Tapuae Mid")
H_values <- c(0.005, 0.01, 0.02, 0.05, 0.10)
depth_labels <- paste0(H_values * 100, " cm")
t_values <- seq(0, 6, by = 0.01)

blues <- colorRampPalette(brewer.pal(9, "Blues")[2:9])(length(H_values))

reds <- colorRampPalette(brewer.pal(9, "Reds")[2:9])(length(H_values))

predict_abs <- function(t, H, p) {                                              # Equations in SI
  
  V_PW <- p$Porosity * H * p$`Area (m2)` * 1000
  
  M_SP <- (1 - p$Porosity) * H * p$`Area (m2)` * p$`Density (g/cm3)` * 1e6
  
  V_eff <- V_PW + M_SP * p$`Kd (L/g)`
  
  A <- p$`Q (L/d)` / V_eff
  
  B <- (p$`Q (L/d)` / p$`Volume (L)`) * (1 + p$`Volume (L)` / V_eff)
  
  (A / B) * p$Abs_t0 + (1 - A / B) * p$Abs_t0 * exp(-B * t)                     # Model equation
}

par_plot <- par %>%
  filter(Station %in% stations_show)

model_curves <- bind_rows(
  lapply(seq_len(nrow(par_plot)), function(i) {
    
    p <- par_plot[i, ]
    
    bind_rows(lapply(seq_along(H_values), function(j) {
      
      tibble(Station = p$Station, Chamber = p$Chamber, Time = t_values,
        Abs = predict_abs(t_values, H_values[j], p),
        H_label = depth_labels[j], depth_id = j)
    }))
  })
)

model_curves <- model_curves %>%
  mutate(H_label = factor(H_label, levels = depth_labels),
         curve_colour = if_else(Station == "Tapuae MR",
                                blues[depth_id], reds[depth_id]))

fit_curves <- bind_rows(
  lapply(seq_len(nrow(par_plot)), function(i) {
    
    p <- par_plot[i, ]
    
    fit <- depth_fitted %>%
      filter(Station == p$Station, Chamber == p$Chamber)
    
    tibble(Station = p$Station, Chamber = p$Chamber, Time = t_values,
      Abs = predict_abs(t_values, fit$H_cm / 100, p))
  })
)

observations <- raw %>%
  filter(Station %in% stations_show, !is.na(Abs), !is.na(Time))

fit_labels <- depth_fitted %>%
  filter(Station %in% stations_show) %>%
  mutate(label = sprintf('H[Q] == "%.1f"~cm', H_cm))

(p <- ggplot() +
  geom_line(data = model_curves, aes(x = Time, y = Abs, group = H_label,
      colour = curve_colour, linewidth = H_label)) +
  geom_line(data = fit_curves, aes(x = Time, y = Abs), colour = "black",
    linewidth = 1, linetype = "dashed") +
  geom_point(data = observations, aes(x = Time, y = Abs), shape = 21,
    fill = "white", colour = "black", size = 1.8, stroke = 0.5) +
  geom_text(data = fit_labels, aes(x = 5.8, y = 0.84, label = label),
    parse = TRUE, hjust = 1, vjust = 1, size = 3) +
  facet_grid(Chamber ~ Station,
    labeller = labeller(Chamber = function(x) paste("Chamber", x))) +
  scale_colour_identity(guide = "none") +
  scale_linewidth_manual(values = setNames(rep(0.7, 5), depth_labels),
                         guide = "none") +
  scale_x_continuous(breaks = 0:6, limits = c(0, 6)) +
  coord_cartesian(ylim = c(0.45, 0.85)) +
  labs(x = "Time (d)", y = "Rhodamine absorbance") +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(),
    strip.background = element_rect(fill = "grey95"),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  ))

ggsave("PWE_model_fitted.png", plot = p,
       width = 5, height = 6, dpi = 600, bg = "white")

#### Thermodynamic diagram Discussion ####

# Initial seawater conditions

DIC_initial <- 2048
AT_initial  <- 2254

# Ocean alkalinity enhancement

AT_OAE  <- 200
DIC_OAE <- 170                                                                  # Assumed dDIC/dAT = 0.85

DIC_after_OAE <- DIC_initial + DIC_OAE
AT_after_OAE  <- AT_initial + AT_OAE

# Organic matter respiration

DIC_resp <- 345                                  

DIC_after_resp <- DIC_after_OAE + DIC_resp
AT_after_resp  <- AT_after_OAE                                                  # Respiration only adds DIC

# Aragonite saturation boundary (Omega = 1)
# -> Take two reference points on the Omega = 1 contour

DIC_ref1 <- 2199.3
AT_ref1  <- 2254

DIC_ref2 <- 2776.5
AT_ref2  <- 2800

slope_sat <- (AT_ref2 - AT_ref1) /                                              # Slope of boundary
  (DIC_ref2 - DIC_ref1)

slope_CD <- 2                                                                   # CaCO3 dissolution adds 2 AT per 1 DIC

# Calculate intersection between saturation boundary and dissolution

# Saturation boundary:
# AT = AT_ref1 + slope_sat * (DIC - DIC_ref1)
# Dissolution:
# AT = AT_after_resp + slope_CD * (DIC - DIC_after_resp)
# -> Both are equal at intersection

DIC_intersection <- (AT_ref1 - slope_sat * DIC_ref1 - AT_after_resp +
                       slope_CD * DIC_after_resp) / (slope_CD - slope_sat)

AT_intersection <- AT_after_resp + slope_CD *
  (DIC_intersection - DIC_after_resp)

CD <- DIC_intersection - DIC_after_resp                                         # Amount of CaCO3 dissolved

DIC_equilibrium <- DIC_initial +
  0.85 * (AT_intersection - AT_initial)

print(data.frame(DIC_intersection = DIC_intersection,
                 AT_intersection  = AT_intersection,
                 CaCO3_dissolved  = CD,
                 DIC_equilibrium  = DIC_equilibrium))

# Construct conceptual diagram

df <- data.frame(Process = c("Initial seawater", "AT addition",
                             "DIC addition (OAE)", "Respiration",
                             "CaCO3 dissolution", "CO2 outgassing"),
                 DIC = c(DIC_initial, DIC_initial, DIC_after_OAE,
                         DIC_after_resp, DIC_intersection, DIC_equilibrium),
                 AT = c(AT_initial, AT_after_OAE, AT_after_OAE,
                        AT_after_resp, AT_intersection, AT_intersection))

DIC_range <- seq(1900e-6, 2800e-6, length.out = 100)
AT_range  <- seq(2000e-6, 2900e-6, length.out = 100)

grid <- expand.grid(DIC = DIC_range, AT  = AT_range)

carb_out <- carb(flag = 15, var1 = grid$AT, var2 = grid$DIC,
                 S = 33.8, T = 13.8, P = 0)

background <- data.frame(DIC = grid$DIC * 1e6, AT  = grid$AT * 1e6,
  OmegaAragonite = carb_out$OmegaAragonite)

arrows <- data.frame(x = head(df$DIC, -1), y = head(df$AT, -1),
                     xend = tail(df$DIC, -1), yend = tail(df$AT, -1))

arrows$xmid <- (arrows$x + arrows$xend) / 2
arrows$ymid <- (arrows$y + arrows$yend) / 2

arrows$x_arrow_start <- arrows$xmid - 0.12 * (arrows$xmid - arrows$x)

arrows$y_arrow_start <- arrows$ymid - 0.12 * (arrows$ymid - arrows$y)

(p <- ggplot() +
  geom_raster(data = background, aes(x = DIC, y = AT, fill = OmegaAragonite),
              interpolate = TRUE) +
  geom_contour(data = background, aes(x = DIC, y = AT, z = OmegaAragonite),
               breaks = 1, colour = "white", linewidth = 0.7) +
  geom_segment(data = arrows, aes(x = x, y = y, xend = xend, yend = yend),
               colour = "black", linewidth = 0.5) +
  geom_segment(data = arrows,
               aes(x = x_arrow_start, y = y_arrow_start, xend = xmid, 
                   yend = ymid), colour = "black", linewidth = 0.5, 
               arrow = arrow(length = grid::unit(0.18,"cm"), type = "closed")) +
  geom_point(data = df, aes(x = DIC, y = AT), size = 2, colour = "black") +
  scale_fill_gradientn(colours = scales::alpha(
    viridisLite::viridis(256, direction = -1), alpha = 0.70),
    guide = "none") +
  coord_cartesian(xlim = c(1930, 2770), ylim = c(2030, 2870), expand = FALSE) +
  scale_x_continuous(breaks = seq(2000, 2700, 100)) +
  scale_y_continuous(breaks = seq(2100, 2800, 100)) +
  labs(x = expression(DIC ~ "(µmol kg"^{-1}*")"),
       y = expression(A[T] ~ "(µmol kg"^{-1}*")")) +
  theme_classic())

ggsave(filename = "OAE_CD_AT_DIC.pdf", plot = p,
  width = 3.5, height = 3.4, units = "in")

# Comparative plot model + experimental data

comp <- data.frame(
  Treatment = rep(c("Control", "+200", "+500", "+1000"), each = 3),
  Parameter = rep(c("O2", "DIC", "AT"), times = 4),
  Mean = c(9.1, 12.4, 8.3, 9.1, 11.5, 6.5, 9.1, 10.1, 3.9, 9.1, 7.9, -0.6))

comp$Parameter <- factor(comp$Parameter,
                         levels = c("O2", "DIC", "AT"))

comp$Treatment <- factor(comp$Treatment,
                         levels = c("Control", "+200", "+500", "+1000"))

(comp_plot <- ggplot(comp, aes(x = Treatment, y = Mean, fill = Parameter)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.6),
             width = 0.4, color = "black", na.rm = TRUE) +
    labs(x = NULL,
         y = expression(paste(Flux, " (mmol m"^-2, " d"^-1, ")")),
         fill = NULL) +
    scale_fill_manual(values =
                        c("O2" = "white", "DIC" = "#005b96", "AT" = "orange"),
                      breaks = c("O2", "DIC", "AT"),
                      labels = c(expression(paste(O[2])), "DIC", "AT")) +
    scale_y_continuous(
      breaks = seq(-2, 12, length.out = 8),
      limits = c(-2, 13)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"),
          axis.ticks = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"),
          axis.title = element_text(size = 14, color = "black"),
          panel.grid.major.x = element_blank(),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "black",
                                      fill = NA, linewidth = 0.5),
          legend.position = "right",
          legend.text = element_text(size = 12),
          legend.title = element_text(size = 14)))

ggsave("plot_comp_model.png", plot = comp_plot,
       width = 4, height = 2.5, units = "in", dpi = 600)

comp_real <- data.frame(
  Treatment = rep(c("Control", "+200", "+500", "+1000"), each = 3),
  Parameter = rep(c("O2", "DIC", "AT"), times = 4),
  Mean = c(4.8, 12.4, 9.6,
           4.2, 9.4, 6.6,
           4.9, 7.7, 3.7,
           4.2, 4.3, -1.4),
  SD = c(0.2, 0.0, 0.4,
         0.7, 2.2, 0.7,
         0.4, 1.1, 0.2,
         0.3, 0.3, 0.3))

comp_real$Parameter <- factor(comp_real$Parameter,
  levels = c("O2", "DIC", "AT"))

comp_real$Treatment <- factor(comp_real$Treatment,
  levels = c("Control", "+200", "+500", "+1000"))

(comp_real_plot <- ggplot(comp_real,
                          aes(x = Treatment, y = Mean, fill = Parameter)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.6),
      width = 0.4, color = "black", na.rm = TRUE) +
    geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD),
      position = position_dodge(width = 0.6), width = 0.15, linewidth = 0.5) +
    labs(x = NULL, y = expression(paste(Flux, " (mmol m"^-2, " d"^-1, ")")),
      fill = NULL) +
    scale_fill_manual(values = c("O2" = "white", "DIC" = "#005b96",
                                 "AT" = "orange"),
                      breaks = c("O2", "DIC", "AT"), labels = c(
                        expression(O[2]), "DIC", "AT")) +
    scale_y_continuous(breaks = seq(-2, 12, length.out = 8),
                       limits = c(-2, 13)) +
    theme_minimal() +
    theme(axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, color = "black"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      legend.position = "right",
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14)
    )
)

ggsave("plot_comp_real_model.png", plot = comp_real_plot, width = 4,
       height = 2.5, units = "in", dpi = 600)
