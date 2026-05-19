
### Bootstrapping and Monte-Carlo Simulation of Transpiration to assess observation and ...
#... parameter uncertainty

## Use sapflow dataset with individual Tree IDs (data.sapflow.TreeID)...
# ... and dataset on environmental data (env_daily)



## Load all models that will later be used to conductance montecarlo sampling of modell parameters

Gc_model_Control <- function(PAR, VPD, LAI_canopy,
                             Gcmax, D50,
                             Q50 = 30, kQ = 0.1) {
  
  f_PAR <- kQ * log((PAR + Q50) /
                      (PAR * exp(-kQ * LAI_canopy) + Q50))
  f_VPD <- 1 / (1 + VPD / D50)
  Gcmax * f_PAR * f_VPD
}



Gc_model_fSWC_linear <- function(PAR, VPD, LAI_canopy,
                                 Gcmax, D50, f_soil_tree,
                                 Q50 = 30, kQ = 0.1) {
  
  f_PAR  <- kQ * log((PAR + Q50) /
                       (PAR * exp(-kQ * LAI_canopy) + Q50))
  
  f_VPD  <- 1 / (1 + VPD / D50)
  
  Gcmax * f_PAR * f_VPD * f_soil_tree
}

Gc_model_power <- function(PAR, VPD, theta_s, LAI_canopy,
                           Gcmax, D50, p,
                           Q50 = 30, kQ = 0.1) {
  
  f_PAR <- kQ * log((PAR + Q50) /
                      (PAR * exp(-kQ * LAI_canopy) + Q50))
  
  f_VPD <- 1 / (1 + VPD / D50)
  
  theta_s <- pmin(1, pmax(0, theta_s))  
  f_theta <- theta_s^p
  
  Gcmax * f_PAR * f_VPD * f_theta
}


Gc_model_Zhang <- function(PAR, VPD, LAI,
                           Gcmax, D50, f_Zhang,
                           Q50 = 30, kQ = 0.1) {
  
  f_PAR <- kQ * log((PAR + Q50) /
                      (PAR * exp(-kQ * LAI) + Q50))
  
  f_VPD <- 1 / (1 + VPD / D50)
  
  Gcmax * f_PAR * f_VPD * f_Zhang
}



calc_fZhang <- function(df, N) {
  
  df <- df %>% arrange(Date)
  
  P  <- slide_dbl(df$net_rainfall, sum, .before = N, .complete = FALSE)
  PET <- slide_dbl(df$PET_mm_day,  sum, .before = N, .complete = FALSE)
  
  f_Zhang <- ifelse(PET > 0, pmin(1, P / PET), NA_real_)
  
  df %>%
    mutate(
      f_Zhang = f_Zhang,
      full_window = !is.na(slide_dbl(net_rainfall, sum, .before = N, .complete = TRUE))
    )
}



Gc_model_fT <- function(PAR, VPD, LAI, Gcmax, Q50, D50, kQ, fT) {
  
  f_PAR <- kQ * log((PAR + Q50) / (PAR * exp(-kQ * LAI) + Q50))
  f_VPD <- 1 / (1 + VPD / D50)
  
  Gc <- Gcmax * f_PAR * f_VPD * fT
  Gc
}



compute_f_zhang_canopy <- function(df, N_dry) {
  
  df %>%
    arrange(Date) %>%
    mutate(
      full_window = TRUE,
      P_accum_dry   = slide_dbl(net_rainfall, sum, .before = N_dry, .complete = FALSE),
      PET_accum_dry = slide_dbl(PET_mm_day,   sum, .before = N_dry, .complete = FALSE),
      f_zhang_canopy = ifelse(PET_accum_dry > 0,
                              pmin(1, P_accum_dry / PET_accum_dry),
                              NA_real_) 
    )
}

compute_fT_canopy <- function(df, alpha, threshold) {
  
  df <- df %>% arrange(Date)
  
  fT <- numeric(nrow(df))
  current_event_start <- 1
  fT[1] <- df$f_zhang_canopy[1]   # first day
  
  for (i in 2:nrow(df)) {
    
    # exponential decay from current event start
    delta_t <- i - current_event_start
    fT_current <- df$f_zhang_canopy[current_event_start] * exp(-alpha * delta_t)
    
    # compute potential new event
    small_rain <- df$net_rainfall[i] > threshold
    f_LP_new   <- df$f_zhang_canopy[i]
    
    if (small_rain && !is.na(f_LP_new) && f_LP_new >= fT_current) {
      # reset drying cycle
      current_event_start <- i
      fT[i] <- f_LP_new
    } else {
      # continue drying
      fT[i] <- fT_current
    }
  }
  
  df$fT <- pmin(1, pmax(0, fT))
  df
}


#### Define rainy seasons

dates  <- env_daily$Date
nDays  <- length(dates)

all_dates <- env_daily$Date 
rainy_idx <- (all_dates >= as.Date("2019-11-26") & all_dates <= as.Date("2020-04-24")) |
  (all_dates >= as.Date("2020-11-14") & all_dates <= as.Date("2021-04-21"))

dates_rs <-  all_dates[rainy_idx]

all_dates <- env_daily$Date   
n_dates  <- length(all_dates)



# =========================================================
# BOOTSTRAP TRANSPIRATION
# =========================================================

tree_ids <- unique(data.sapflow.TreeID$Tree_ID)

T_boot <- matrix(NA_real_, nDays, nBoot)

for (b in seq_len(nBoot)) {
  
  sf_b <- data.sapflow.TreeID %>%
    filter(Tree_ID %in% sample(tree_ids, length(tree_ids), replace = TRUE)) %>%
    group_by(Date) %>%
    summarise(
      T_g_m2 = mean(Sap_g_daytime_m2canopy, na.rm = TRUE),
      .groups = "drop"
    )
  
  T_boot[, b] <- env_daily %>%
    left_join(sf_b, by = "Date") %>%
    transmute(
      T_kg_m2 = replace_na(T_g_m2, 0) / 1000
    ) %>%
    pull(T_kg_m2)
  
  if (anyNA(T_boot[, b])) {
    warning("Bootstrap ", b, ": NA values present.")
  }
}

T_boot <- T_boot[rainy_idx, ]

# =========================================================
# SUMMARY STATISTICS
# =========================================================

df_T_boot_summary <- tibble(
  Date = dates_rs,
  T_obs_boot_mean = rowMeans(T_boot, na.rm = TRUE),
  T_obs_boot_sd   = apply(T_boot, 1, sd, na.rm = TRUE)
) %>%
  left_join(
    data.sapflow.TreeID %>%
      group_by(Date) %>%
      summarise(
        T_obs_mean_of8 = mean(Sap_g_daytime_m2canopy, na.rm = TRUE) / 1000,
        .groups = "drop"
      ),
    by = "Date"
  )

# =========================================================
# ENV HELPERS
# =========================================================

Gc_to_Trans <- function(Gc, env) {
  
  eps <- env$slope.daytime / env$psy.daytime
  aero_pref <- env$air.density.daytime * cp / env$psy.daytime
  
  (eps * env$A_canopy_Wm2 +
      aero_pref * env$mean.VPD.daytime * env$Ga) /
    (eps + 1 + (env$Ga / Gc)) *
    env$sunlight.seconds / lambda_J
}

sample_pos <- function(mu, rel_sd = 0.15, minval = 1e-6) {
  max(abs(rnorm(1, mu, rel_sd * mu)), minval)
}

sample_theta_bounds <- function(thmin, thmax, rel_sd = 0.15) {
  c(
    rnorm(1, thmin, rel_sd * thmin),
    max(rnorm(1, thmax, rel_sd * thmax),
        rnorm(1, thmin, rel_sd * thmin) + 0.01)
  )
}

sample_N <- function(Nopt, width = 3) {
  sample(max(1, Nopt - width): (Nopt + width), 1)
}



######################### Leuning #########################################


nMC <- 500
Trans_MC_Leuning <- matrix(NA, n_dates, nMC)

for (i in seq_len(nMC)) {
  
  Gcmax_i <- sample_pos(0.0346)
  D50_i   <- sample_pos(0.77)
  
  Gc_i <- Gc_model_Control(
    PAR = env_daily$PAR_Wm2_sunlight,
    VPD = env_daily$mean.VPD.daytime,
    LAI_canopy = env_daily$LAI_canopy,
    Gcmax = Gcmax_i,
    Q50 = 30,
    D50 = D50_i,
    kQ = 0.1
  )
  
  Trans_MC_Leuning[, i] <- Gc_to_Trans(Gc_i, env_daily)
}


Trans_MC_Leuning <- Trans_MC_Leuning[rainy_idx, ]

Trans_Leuning_mean <- apply(Trans_MC_Leuning, 1, median, na.rm = TRUE)
Trans_Leuning_sd   <- apply(Trans_MC_Leuning, 1, sd,     na.rm = TRUE)


df_T_MC_Leuning <- tibble(
  Date        = dates_rs,
  T_pred_mean = Trans_Leuning_mean,
  T_pred_sd   = Trans_Leuning_sd
)

df_T_compare_Leuning <- df_T_MC_Leuning %>%
  left_join(df_T_boot_summary, by = "Date") 

obs_sd_mean_Leuning  <- mean(df_T_compare_Leuning$T_obs_boot_sd, na.rm = TRUE)
obs_rel_unc_Leuning  <- 100 * obs_sd_mean_Leuning / mean(df_T_compare_Leuning$T_obs_boot_mean, na.rm = TRUE)
mod_sd_mean_Leuning  <- mean(df_T_compare_Leuning$T_pred_sd, na.rm = TRUE)
mod_rel_unc_Leuning  <- 100 * mod_sd_mean_Leuning / mean(df_T_compare_Leuning$T_pred_mean, na.rm = TRUE)

lab_sci <- function(x) {
  sapply(x, function(val) {
    if (val == 0) return("0")  # plain 0, no scientific notation
    
    exp  <- floor(log10(abs(val)))
    base <- val / (10^exp)
    
  
    base_str <- sub("\\.0$", "", sprintf("%.1f", base))
    
    sprintf("%s%%*%%10^%d", base_str, exp)
  })
}

format_sci_unicode <- function(x, digits = 2) {
  if (is.na(x) || x == 0) return("0")
  
  e <- floor(log10(abs(x)))
  m <- x / (10^e)
  supers <- c("0", "¹", "²", "³", "⁴", "⁵", "⁶", "⁷", "⁸", "⁹")
  e_abs_str <- strsplit(as.character(abs(e)), "")[[1]]
  e_super <- paste0(supers[as.integer(e_abs_str) + 1], collapse = "")
  sign <- if (e < 0) "\u207B" else "" 
  expo <- if (e == 0) "" else paste0(sign, e_super)
  paste0(format(round(m, digits), trim = TRUE, scientific = FALSE),
         "\u00D7", "10", expo)   # ×10⁻⁵
}

lbl_obs_sd_val <- round(obs_sd_mean_Leuning, digits = 3)
lbl_mod_sd_val <- round(mod_sd_mean_Leuning, digits = 3)
lbl_obs_sd   <- paste0("Obs. SD (mean) = ", lbl_obs_sd_val)
lbl_obs_unc  <- sprintf("Obs. uncert. = %.1f%%", obs_rel_unc_Leuning)
lbl_mod_sd   <- paste0("Pred. SD (mean) = ", lbl_mod_sd_val)
lbl_mod_unc  <- sprintf("Pred. uncert. = %.1f%%", mod_rel_unc_Leuning)

lbl_block <- paste(lbl_obs_sd,
                   lbl_obs_unc,
                   lbl_mod_sd,
                   lbl_mod_unc,
                   sep = "\n")

theme_pub <- theme_classic() +
  theme(
    legend.position = "none",
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text  = element_text(size = 10),
    strip.text = element_text(size = 10, face = "bold"),
    strip.background = element_blank(),
    strip.placement = "outside")



BMC_Leuning <- ggplot(df_T_compare_Leuning, aes(x = T_obs_boot_mean, y = T_pred_mean)) +
  
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    linewidth = 0.6,
    color = "grey40"
  ) +

  geom_point(
    shape = 21,
    size = 0.5,
    fill = "white", 
    alpha=0.6,
    color = "grey60"
  ) +
  
  
  # model uncertainty (vertical)
  geom_errorbar(
    aes(
      ymin = T_pred_mean - T_pred_sd,
      ymax = T_pred_mean + T_pred_sd),
    width = 0,
    linewidth = 0.2,
    alpha = 0.25,
    color = "#8172B3"
  ) +
  
  # observational uncertainty (horizontal)
  geom_errorbarh(
    aes(
      xmin = T_obs_boot_mean - T_obs_boot_sd,
      xmax = T_obs_boot_mean + T_obs_boot_sd),
    height = 0,
    linewidth = 0.2,
    alpha = 0.4,
    color = "#CCB974"
  ) +
  

  annotate(
    "text",
    x = 0,
    y =0.4,
    hjust = 0,
    vjust = 1.1,
    size = 1.5,
    label = lbl_block
  ) +
  
  scale_x_continuous(limits = c(0,0.4),breaks=c(0,0.2,0.4), expand=c(0.02,0.02))+
  scale_y_continuous(limits = c(0,0.4),breaks=c(0,0.2,0.4), expand=c(0.02,0.02))+
  
  theme_pub+
  ggtitle(expression(italic(Control)))+
  theme(plot.title = element_text(hjust = 0.5, size=10))  

BMC_Leuning





####################################### Linear ###############################################

Trans_MC_linear <- matrix(NA, n_dates, nMC)

for (i in seq_len(nMC)) {
  
  Gcmax_i <- sample_pos(0.0345)
  D50_i   <- sample_pos(1.98)
  
  th <- sample_theta_bounds(9.4*5, 20.4*5)
  f_soil <- (env_daily$RWC.subcanopy.complete - th[1]) / (th[2] - th[1])
  f_soil <- pmin(1, pmax(0, f_soil))
  
  Gc_i <- Gc_model_fSWC_linear(
    PAR = env_daily$PAR_Wm2_sunlight,
    VPD = env_daily$mean.VPD.daytime,
    LAI_canopy = env_daily$LAI_canopy,
    Gcmax = Gcmax_i,
    Q50 = 30,
    D50 = D50_i,
    f_soil_tree = f_soil,
    kQ = 0.1
  )
  
  Trans_MC_linear[, i] <- Gc_to_Trans(Gc_i, env_daily)
}
Trans_MC_linear <- Trans_MC_linear[rainy_idx, ]

Trans_linear_mean <- apply(Trans_MC_linear, 1, median, na.rm = TRUE)
Trans_linear_sd   <- apply(Trans_MC_linear, 1, sd,     na.rm = TRUE)


df_T_MC_linear <- tibble(
  Date        = dates_rs,
  T_pred_mean = Trans_linear_mean,
  T_pred_sd   = Trans_linear_sd
)

df_T_compare_linear <- df_T_MC_linear %>%
  left_join(df_T_boot_summary, by = "Date")

obs_sd_mean_linear  <- mean(df_T_compare_linear$T_obs_boot_sd, na.rm = TRUE)
obs_rel_unc_linear  <- 100 * obs_sd_mean_linear / mean(df_T_compare_linear$T_obs_boot_mean, na.rm = TRUE)
mod_sd_mean_linear  <- mean(df_T_compare_linear$T_pred_sd, na.rm = TRUE)
mod_rel_unc_linear  <- 100 * mod_sd_mean_linear / mean(df_T_compare_linear$T_pred_mean, na.rm = TRUE)

lbl_obs_sd_val <- round(obs_sd_mean_linear, digits = 3)
lbl_mod_sd_val <- round(mod_sd_mean_linear, digits = 3)
lbl_obs_sd   <- paste0("Obs. SD (mean) = ", lbl_obs_sd_val)
lbl_obs_unc  <- sprintf("Obs. uncert. = %.1f%%", obs_rel_unc_linear)
lbl_mod_sd   <- paste0("Pred. SD (mean) = ", lbl_mod_sd_val)
lbl_mod_unc  <- sprintf("Pred. uncert. = %.1f%%", mod_rel_unc_linear)

lbl_block <- paste(lbl_mod_sd,
                   lbl_mod_unc,
                   sep = "\n")



BMC_linear <- ggplot(df_T_compare_linear, aes(x = T_obs_boot_mean, y = T_pred_mean)) +
  
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    linewidth = 0.6,
    color = "grey40"
  ) +
  
  # points
  geom_point(
    shape = 21,
    size = 0.5,
    fill = "white", 
    alpha=0.6,
    color = "#55A868"
  ) +
  
  
  # model uncertainty (vertical)
  geom_errorbar(
    aes(
      ymin = T_pred_mean - T_pred_sd,
      ymax = T_pred_mean + T_pred_sd),
    width = 0,
    linewidth = 0.2,
    alpha = 0.25,
    color = "#8172B3"
  ) +
  
  # observational uncertainty (horizontal)
  geom_errorbarh(
    aes(
      xmin = T_obs_boot_mean - T_obs_boot_sd,
      xmax = T_obs_boot_mean + T_obs_boot_sd),
    height = 0,
    linewidth = 0.2,
    alpha = 0.4,
    color = "#CCB974"
  ) +
  
  
  
  
  # annotation
  annotate(
    "text",
    x = 0,
    y =0.4,
    hjust = 0,
    vjust = 1.1,
    size = 1.5,
    label = lbl_block
  ) +
  
  scale_x_continuous(limits = c(0,0.4),breaks=c(0,0.2,0.4), expand=c(0.02,0.02))+
  scale_y_continuous(limits = c(0,0.4),breaks=c(0,0.2,0.4), expand=c(0.02,0.02))+
  
  theme_pub+
  ggtitle(expression(italic(f[ linear ])))+
  theme(plot.title = element_text(hjust = 0.5, size=10))  




###################################### Power ##################################################


Trans_MC_power <- matrix(NA, n_dates, nMC)

for (i in seq_len(nMC)) {
  
  Gcmax_i <- sample_pos(0.0343)
  D50_i   <- sample_pos(1.51)
  p_i     <- sample_pos(0.73)
  
  th <- sample_theta_bounds(9.4*5, 20.4*5)
  theta_s <- (env_daily$RWC.subcanopy.complete - th[1]) / (th[2] - th[1])
  theta_s <- pmin(1, pmax(0, theta_s))
  
  Gc_i <- Gc_model_power(
    PAR = env_daily$PAR_Wm2_sunlight,
    VPD = env_daily$mean.VPD.daytime,
    theta_s = theta_s,
    LAI_canopy = env_daily$LAI_canopy,
    Gcmax = Gcmax_i,
    Q50 = 30,
    D50 = D50_i,
    p = p_i,
    kQ = 0.1
  )
  
  Trans_MC_power[, i] <- Gc_to_Trans(Gc_i, env_daily)
}

Trans_MC_power <- Trans_MC_power[rainy_idx, ]

Trans_power_mean <- apply(Trans_MC_power, 1, median, na.rm = TRUE)
Trans_power_sd   <- apply(Trans_MC_power, 1, sd,     na.rm = TRUE)

df_T_MC_power <- tibble(
  Date        = dates_rs,
  T_pred_mean = Trans_power_mean,
  T_pred_sd   = Trans_power_sd
)

df_T_compare_power <- df_T_MC_power %>%
  left_join(df_T_boot_summary, by = "Date")

obs_sd_mean_power  <- mean(df_T_compare_power$T_obs_boot_sd, na.rm = TRUE)
obs_rel_unc_power  <- 100 * obs_sd_mean_power / mean(df_T_compare_power$T_obs_boot_mean, na.rm = TRUE)
mod_sd_mean_power  <- mean(df_T_compare_power$T_pred_sd, na.rm = TRUE)
mod_rel_unc_power  <- 100 * mod_sd_mean_power / mean(df_T_compare_power$T_pred_mean, na.rm = TRUE)

lbl_obs_sd_val <- round(obs_sd_mean_power, digits = 3)
lbl_mod_sd_val <- round(mod_sd_mean_power, digits = 3)
lbl_obs_sd   <- paste0("Obs. SD (mean) = ", lbl_obs_sd_val)
lbl_obs_unc  <- sprintf("Obs. uncert. = %.1f%%", obs_rel_unc_power)
lbl_mod_sd   <- paste0("Pred. SD (mean) = ", lbl_mod_sd_val)
lbl_mod_unc  <- sprintf("Pred. uncert. = %.1f%%", mod_rel_unc_power)

lbl_block <- paste(
  lbl_mod_sd,
  lbl_mod_unc,
  sep = "\n")


BMC_power<- ggplot(df_T_compare_power, aes(x = T_obs_boot_mean, y = T_pred_mean)) +
  
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    linewidth = 0.6,
    color = "grey40"
  ) +
  # points
  geom_point(
    shape = 21,
    size = 0.5,
    fill = "white", 
    alpha=0.6,
    color = "#DD8452"
  ) +
  
  
  # model uncertainty (vertical)
  geom_errorbar(
    aes(
      ymin = T_pred_mean - T_pred_sd,
      ymax = T_pred_mean + T_pred_sd),
    width = 0,
    linewidth = 0.2,
    alpha = 0.25,
    color = "#8172B3"
  ) +
  
  # observational uncertainty (horizontal)
  geom_errorbarh(
    aes(
      xmin = T_obs_boot_mean - T_obs_boot_sd,
      xmax = T_obs_boot_mean + T_obs_boot_sd),
    height = 0,
    linewidth = 0.2,
    alpha = 0.4,
    color = "#CCB974"
  ) +
  
  
  
  # annotation
  annotate(
    "text",
    x = 0,
    y =0.4,
    hjust = 0,
    vjust = 1.1,
    size = 1.5,
    label = lbl_block
  ) +
  
  scale_x_continuous(limits = c(0,0.4),breaks=c(0,0.2,0.4), expand=c(0.02,0.02))+
  scale_y_continuous(limits = c(0,0.4),breaks=c(0,0.2,0.4), expand=c(0.02,0.02))+
  
  theme_pub+
  ggtitle(expression(italic(f[ power ])))+
  theme(plot.title = element_text(hjust = 0.5, size=10))  

BMC_power



############################################# Zhang #############################################
best_N_accum_b   <- 25
Gcmax_opt_acc_b  <- 0.0499
D50_opt_acc_b    <- 3

Trans_MC_accum <- matrix(NA, n_dates, nMC)

for (i in seq_len(nMC)) {
  
  Gcmax_i <- sample_pos(Gcmax_opt_acc_b)
  D50_i   <- sample_pos(D50_opt_acc_b)
  N_i     <- sample_N(best_N_accum_b)
  
  df_tmp <- calc_fZhang(env_daily, N_i)
  f_acc  <- df_tmp$f_Zhang
  f_acc[is.na(f_acc)] <- 1
  
  Gc_i <- Gc_model_Zhang(
    PAR = env_daily$PAR_Wm2_sunlight,
    VPD = env_daily$mean.VPD.daytime,
    LAI = env_daily$LAI_canopy,
    Gcmax = Gcmax_i,
    D50 = D50_i,
    f_Zhang = f_acc,
    Q50 = 30,
    kQ = 0.1
  )
  
  Trans_MC_accum[, i] <- Gc_to_Trans(Gc_i, env_daily)
  
}

Trans_MC_accum <- Trans_MC_accum[rainy_idx, ]

Trans_accum_mean <- apply(Trans_MC_accum, 1, median, na.rm = TRUE)
Trans_accum_sd   <- apply(Trans_MC_accum, 1, sd,     na.rm = TRUE)

df_T_MC_accum <- tibble(
  Date        = dates_rs,
  T_pred_mean = Trans_accum_mean,
  T_pred_sd   = Trans_accum_sd
)

df_T_compare_accum <- df_T_MC_accum %>%
  left_join(df_T_boot_summary, by = "Date")

obs_sd_mean_accum  <- mean(df_T_compare_accum$T_obs_boot_sd, na.rm = TRUE)
obs_rel_unc_accum  <- 100 * obs_sd_mean_accum / mean(df_T_compare_accum$T_obs_boot_mean, na.rm = TRUE)
mod_sd_mean_accum  <- mean(df_T_compare_accum$T_pred_sd, na.rm = TRUE)
mod_rel_unc_accum  <- 100 * mod_sd_mean_accum / mean(df_T_compare_accum$T_pred_mean, na.rm = TRUE)

lbl_obs_sd_val <- round(obs_sd_mean_accum, digits = 3)
lbl_mod_sd_val <- round(mod_sd_mean_accum, digits = 3)
lbl_obs_sd   <- paste0("Obs. SD (mean) = ", lbl_obs_sd_val)
lbl_obs_unc  <- sprintf("Obs. uncert. = %.1f%%", obs_rel_unc_accum)
lbl_mod_sd   <- paste0("Pred. SD (mean) = ", lbl_mod_sd_val)
lbl_mod_unc  <- sprintf("Pred. uncert. = %.1f%%", mod_rel_unc_accum)

lbl_block <- paste(
  lbl_mod_sd,
  lbl_mod_unc,
  sep = "\n")



BMC_Zhang <-ggplot(df_T_compare_accum, aes(x = T_obs_boot_mean, y = T_pred_mean)) +
  
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    linewidth = 0.6,
    color = "grey40"
  ) +
  
  # points
  geom_point(
    shape = 21,
    size = 0.5,
    fill = "white", 
    alpha=0.6,
    color = "#937860"
  ) +
  
  
  # model uncertainty (vertical)
  geom_errorbar(
    aes(
      ymin = T_pred_mean - T_pred_sd,
      ymax = T_pred_mean + T_pred_sd),
    width = 0,
    linewidth = 0.2,
    alpha = 0.25,
    color = "#8172B3"
  ) +
  
  # observational uncertainty (horizontal)
  geom_errorbarh(
    aes(
      xmin = T_obs_boot_mean - T_obs_boot_sd,
      xmax = T_obs_boot_mean + T_obs_boot_sd),
    height = 0,
    linewidth = 0.2,
    alpha = 0.4,
    color = "#CCB974"
  ) +
  
  
  # annotation
  annotate(
    "text",
    x = 0,
    y =0.4,
    hjust = 0,
    vjust = 1.1,
    size = 1.5,
    label = lbl_block
  ) +
  
  scale_x_continuous(limits = c(0,0.4),breaks=c(0,0.2,0.4), expand=c(0.02,0.02))+
  scale_y_continuous(limits = c(0,0.4),breaks=c(0,0.2,0.4), expand=c(0.02,0.02))+
  
  theme_pub+
  ggtitle(expression(italic(f[ Zhang ])))+
  theme(plot.title = element_text(hjust = 0.5, size=10))  




############################################ Drying ###########################################
best_N_b         <- 5
best_alpha_b     <-  0.04
best_threshold_b <- 0.1
Gcmax_opt_drying_b <- 0.0291
D50_opt_drying_b   <- 2.45

Trans_MC_drying <- matrix(NA, n_dates, nMC)

for (i in seq_len(nMC)) {
  
  Gcmax_i <- sample_pos(Gcmax_opt_drying_b)
  D50_i   <- sample_pos(D50_opt_drying_b)
  N_i     <- sample_N(best_N_b)
  alpha_i <- sample_pos(best_alpha_b)
  Pmin_i  <- sample_pos(best_threshold_b)
  
  df1 <- compute_f_zhang_canopy(env_daily, N_i)
  df2 <- compute_fT_canopy(df1, alpha = alpha_i, threshold = Pmin_i)
  df2$fT[is.na(df2$fT)] <- 1
  
  Gc_i <- Gc_model_fT(
    PAR = df2$PAR_Wm2_sunlight,
    VPD = df2$mean.VPD.daytime,
    LAI = df2$LAI_canopy,
    Gcmax = Gcmax_i,
    Q50 = 30,
    D50 = D50_i,
    kQ = 0.1,
    fT = df2$fT
  )
  
  Trans_MC_drying[, i] <- Gc_to_Trans(Gc_i, env_daily)
}

Trans_MC_drying<- Trans_MC_drying[rainy_idx, ]


Trans_drying_mean <- apply(Trans_MC_drying, 1, median, na.rm = TRUE)
Trans_drying_sd   <- apply(Trans_MC_drying, 1, sd,     na.rm = TRUE)


df_T_MC_drying <- tibble(
  Date        = dates_rs,
  T_pred_mean = Trans_drying_mean,
  T_pred_sd   = Trans_drying_sd
)

df_T_compare_drying <- df_T_MC_drying %>%
  left_join(df_T_boot_summary, by = "Date")

obs_sd_mean_drying  <- mean(df_T_compare_drying$T_obs_boot_sd, na.rm = TRUE)
obs_rel_unc_drying  <- 100 * obs_sd_mean_drying / mean(df_T_compare_drying$T_obs_boot_mean, na.rm = TRUE)
mod_sd_mean_drying  <- mean(df_T_compare_drying$T_pred_sd, na.rm = TRUE)
mod_rel_unc_drying  <- 100 * mod_sd_mean_drying / mean(df_T_compare_drying$T_pred_mean, na.rm = TRUE)

lbl_obs_sd_val <- round(obs_sd_mean_drying, digits = 3)
lbl_mod_sd_val <- round(mod_sd_mean_drying, digits = 3)
lbl_obs_sd   <- paste0("Obs. SD (mean) = ", lbl_obs_sd_val)
lbl_obs_unc  <- sprintf("Obs. uncert. = %.1f%%", obs_rel_unc_drying)
lbl_mod_sd   <- paste0("Pred. SD (mean) = ", lbl_mod_sd_val)
lbl_mod_unc  <- sprintf("Pred. uncert. = %.1f%%", mod_rel_unc_drying)

lbl_block <- paste(
  lbl_mod_sd,
  lbl_mod_unc,
  sep = "\n")



BMC_drying <- ggplot(df_T_compare_drying, aes(x = T_obs_boot_mean, y = T_pred_mean)) +
  
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    linewidth = 0.6,
    color = "grey40"
  ) +
  # points
  geom_point(
    shape = 21,
    size = 0.5,
    fill = "white", 
    alpha=0.6,
    color = "#4C72B0"
  ) +
  
  
  # model uncertainty (vertical)
  geom_errorbar(
    aes(
      ymin = T_pred_mean - T_pred_sd,
      ymax = T_pred_mean + T_pred_sd),
    width = 0,
    linewidth = 0.2,
    alpha = 0.25,
    color = "#8172B3"
  ) +
  
  # observational uncertainty (horizontal)
  geom_errorbarh(
    aes(
      xmin = T_obs_boot_mean - T_obs_boot_sd,
      xmax = T_obs_boot_mean + T_obs_boot_sd),
    height = 0,
    linewidth = 0.2,
    alpha = 0.4,
    color = "#CCB974"
  ) +
  
  
  # annotation
  annotate(
    "text",
    x = 0,
    y =0.4,
    hjust = 0,
    vjust = 1.1,
    size = 1.5,
    label = lbl_block
  ) +
  
  scale_x_continuous(limits = c(0,0.4),breaks=c(0,0.2,0.4), expand=c(0.02,0.02))+
  scale_y_continuous(limits = c(0,0.4),breaks=c(0,0.2,0.4), expand=c(0.02,0.02))+
  theme_pub+
  ggtitle(expression(italic(f[ drying ])))+
  theme(plot.title = element_text(hjust = 0.5, size=10))  





##### Calculate performance metrices under parameter uncertainty ########################

kge_decompose <- function(obs, sim) {
  ok <- is.finite(obs) & is.finite(sim)
  obs <- obs[ok]
  sim <- sim[ok]
  
  if (length(obs) < 10) {
    return(c(KGE = NA, r = NA, alpha = NA, beta = NA))
  }
  
  r     <- cor(obs, sim)
  alpha <- sd(sim) / sd(obs)
  beta  <- mean(sim) / mean(obs)
  
  KGE <- 1 - sqrt((r - 1)^2 + (alpha - 1)^2 + (beta - 1)^2)
  
  c(KGE = KGE, r = r, alpha = alpha, beta = beta)
}

compute_MC_metrics_vs_meanObs <- function(Trans_MC, df_obs, model_name) {
  
  obs <- df_obs$T_obs_mean_of8
  
  n_MC <- ncol(Trans_MC)
  
  metrics <- tibble(
    model = character(),
    iter  = integer(),
    KGE   = numeric(),
    r     = numeric(),
    alpha = numeric(),
    beta  = numeric(),
    RMSE  = numeric(),
    MAE   = numeric(),
    NSE   = numeric(),
    BIAS  = numeric()
  )
  
  for (i in seq_len(n_MC)) {
    
    pred <- Trans_MC[, i]
    
    ok <- is.finite(obs) & is.finite(pred)
    if (sum(ok) < 10) next
    
    o <- obs[ok]
    p <- pred[ok]
    
    kge_vals <- kge_decompose(o, p)
    
    metrics <- metrics %>%
      add_row(
        model = model_name,
        iter  = i,
        KGE   = kge_vals["KGE"],
        r     = kge_vals["r"],
        alpha = kge_vals["alpha"],
        beta  = kge_vals["beta"],
        RMSE  = sqrt(mean((p - o)^2)),
        MAE   = mean(abs(p - o)),
        NSE   = 1 - sum((p - o)^2) / sum((o - mean(o))^2),
        BIAS  = mean(p - o)
      )
  }
  
  metrics
}


metrics_meanObs_all <- bind_rows(
  compute_MC_metrics_vs_meanObs(Trans_MC_Leuning, df_T_boot_summary, "Leuning"),
  compute_MC_metrics_vs_meanObs(Trans_MC_linear,  df_T_boot_summary, "Linear"),
  compute_MC_metrics_vs_meanObs(Trans_MC_power,   df_T_boot_summary, "Power"),
  compute_MC_metrics_vs_meanObs(Trans_MC_accum,   df_T_boot_summary, "Accumulation"),
  compute_MC_metrics_vs_meanObs(Trans_MC_drying,  df_T_boot_summary, "Drying")
)



metrics_meanObs_summary <- metrics_meanObs_all %>%
  group_by(model) %>%
  summarise(
    KGE_mean  = mean(KGE,  na.rm = TRUE),
    KGE_sd    = sd(KGE,    na.rm = TRUE),
    NSE_mean  = mean(NSE,  na.rm = TRUE),
    NSE_sd    = sd(NSE,    na.rm = TRUE),
    RMSE_mean = mean(RMSE, na.rm = TRUE),
    RMSE_sd   = sd(RMSE,   na.rm = TRUE),
    MAE_mean  = mean(MAE,  na.rm = TRUE),
    MAE_sd    = sd(MAE,    na.rm = TRUE),
    alpha_mean= mean(alpha, na.rm = TRUE),
    alpha_sd= sd(alpha, na.rm = TRUE),
    beta_mean = mean(beta,  na.rm = TRUE),
    beta_sd = sd(beta,  na.rm = TRUE)
  )

metrics_meanObs_summary


