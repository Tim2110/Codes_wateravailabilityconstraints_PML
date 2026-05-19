

### Bootstrapping and Monte-Carlo Simulation of Subcanopy soil evaporation to assess observation and ...
#... parameter uncertainty

## Use sapflow dataset with individual Tree IDs (data.sapflow), environmental data (env_daily),...
#... and grass transpiration dataset

data.sapflow <- read_delim("Sapflow_Mopane_data.csv")

data.sapflow <- data.sapflow %>%
  dplyr::select(Date, Tree_ID ,Sap_g_daytime_m2canopy) %>%
  mutate(T_tree_mm = Sap_g_daytime_m2canopy/1000)


data.grass.transpiration <- data.grass.transpiration %>%
  dplyr::select(Date, Transpiration_grass_subcanopy)

env.daily <- left_join(env.daily, data.grass.transpiration, by="Date")

############################ Bootstrap ################################

nBoot    <- 1000
nMC      <- 500
cv_grass <- 0.15

dates_full <- env.daily$Date
n_days     <- length(dates_full)


# define rainy seasons
eval_idx <- (
  (dates_full >= as.Date("2019-11-26") & dates_full <= as.Date("2020-04-24")) |
    (dates_full >= as.Date("2020-11-14") & dates_full <= as.Date("2021-04-21"))
)



#### Bootstrapping 

sap_by_day <- split(data.sapflow$T_tree_mm, data.sapflow$Date)
sap_by_day <- lapply(sap_by_day, function(x) x[is.finite(x)])


E_obs_boot <- matrix(NA_real_, n_days, nBoot)

for (b in seq_len(nBoot)) {
  
  # ---- tree transpiration bootstrap ----
  T_tree_boot <- numeric(n_days)
  
  for (i in seq_len(n_days)) {
    
    vals <- sap_by_day[[as.character(dates_full[i])]]
    
    if (is.null(vals) || length(vals) == 0) {
      T_tree_boot[i] <- NA_real_
    } else {
      T_tree_boot[i] <- mean(sample(vals, replace = TRUE))
    }
  }
  
  # ---- grass transpiration uncertainty ----
  T_grass_boot <- pmax(
    env.daily$Transpiration_grass_subcanopy *
      (1 + rnorm(n_days, mean = 0, sd = cv_grass)),
    0
  )
  
  # ---- soil evaporation residual ----
  E_raw <- env.daily$Diff.RWC.subcanopy.complete -
    T_tree_boot -
    T_grass_boot
  
  # ---- remove if above maximal potential evaporation ----
  E_obs <- E_raw
  E_obs[E_raw < 0] <- NA
  E_obs[E_raw > env.daily$ET0_subcanopy] <- NA
  
  E_obs_boot[, b] <- E_obs
}


E_obs_mean_full <- rowMeans(E_obs_boot, na.rm = TRUE)
E_obs_sd_full   <- apply(E_obs_boot, 1, sd, na.rm = TRUE)


PT_evap <- function(f, slope, psy, A_Wm2, t_sun) {
  Eeq_Wm2 <- (slope / (slope + psy)) * A_Wm2
  f * Eeq_Wm2 * t_sun / 2.45e6
}


## Monte Carlo simulations


############################ fSWC_linear ################################
theta_min_subcanopy <- 7.2
theta_max_subcanopy <- 30.8

sd_thmin <- 0.15 * theta_min_subcanopy
sd_thmax <- 0.15 * theta_max_subcanopy

sample_thmin <- function() rnorm(1, theta_min_subcanopy, sd_thmin)
sample_thmax <- function() rnorm(1, theta_max_subcanopy, sd_thmax)

E_pred_fsoil <- matrix(NA_real_, n_days, nMC)

for (i in seq_len(nMC)) {
  
  thmin_i <- sample_thmin()
  thmax_i <- sample_thmax()
  
  theta_s <- (env.daily$RWC.subcanopy10 - thmin_i) /
    (thmax_i - thmin_i)
  theta_s <- pmin(1, pmax(0, theta_s))
  
  E_pred_fsoil[, i] <- PT_evap(
    theta_s,
    env.daily$slope.daytime,
    env.daily$psy.daytime,
    env.daily$A_subcanopy_soil_Wm2,
    env.daily$sunlight.seconds
  )
}



############################ Power ################################
p_subcanopy <- 1.22

sd_p <- 0.15 * p_subcanopy
sample_p <- function() max(1e-6, rnorm(1, p_subcanopy, sd_p))

E_pred_pow <- matrix(NA_real_, n_days, nMC)

for (i in seq_len(nMC)) {
  
  thmin_i <- sample_thmin()
  thmax_i <- sample_thmax()
  p_i     <- sample_p()
  
  theta_s <- (env.daily$RWC.subcanopy10 - thmin_i) /
    (thmax_i - thmin_i)
  theta_s <- pmin(1, pmax(0, theta_s))
  
  E_pred_pow[, i] <- PT_evap(
    theta_s ^ p_i,
    env.daily$slope.daytime,
    env.daily$psy.daytime,
    env.daily$A_subcanopy_soil_Wm2,
    env.daily$sunlight.seconds
  )
}


############################ Zhang ################################
N_Zhang_subcanopy <- 7

sample_N_acc <- function() {
  sample(
    max(1, N_Zhang_subcanopy - 3):
      (N_Zhang_subcanopy + 3),
    1
  )
}

compute_f_accum <- function(df, N) {
  df %>%
    arrange(Date) %>%
    mutate(
      P_acc = slide_dbl(net_rainfall, sum, .before = N, .complete = FALSE),
      E_acc = slide_dbl(ET0_subcanopy/1.26,       sum, .before = N, .complete = FALSE),
      f_acc = ifelse(E_acc > 0, pmin(1, P_acc / E_acc), 1)
    ) %>%
    pull(f_acc)
}

E_pred_accum <- matrix(NA_real_, n_days, nMC)

for (i in seq_len(nMC)) {
  
  f_i <- compute_f_accum(env.daily, sample_N_acc())
  
  E_pred_accum[, i] <- PT_evap(
    f_i,
    env.daily$slope.daytime,
    env.daily$psy.daytime,
    env.daily$A_subcanopy_soil_Wm2,
    env.daily$sunlight.seconds
  )
}




############################ Drying ################################
N_drying_subcanopy <- 6
alpha_drying_subcanopy <- 0.08
threshold_drying_subcanopy <- 0.5 

sd_alpha <- 0.15 * alpha_drying_subcanopy
sd_thr   <- 0.15 * threshold_drying_subcanopy

sample_alpha <- function() max(1e-5, rnorm(1, alpha_drying_subcanopy, sd_alpha))
sample_thr   <- function() max(0,    rnorm(1, threshold_drying_subcanopy, sd_thr))
sample_N_dry <- function() {
  sample(
    max(1, N_drying_subcanopy - 3):
      (N_drying_subcanopy + 3),
    1
  )
}

compute_f_drying <- function(df, N, alpha, thr) {
  
  df <- df %>% arrange(Date)
  n  <- nrow(df)
  
  eff_rain <- df$net_rainfall > thr
  eff_rain[is.na(eff_rain)] <- FALSE
  event_id <- cumsum(eff_rain)
  
  f_start <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    i0 <- max(1, i - N)
    f_start[i] <- pmin(1, sum(df$net_rainfall[i0:i]) /
                         sum(df$ET0_subcanopy[i0:i]/1.26))
  }
  
  f <- numeric(n)
  f_prev <- f_start[1]
  rain_prev <- event_id[1]
  
  for (i in 2:n) {
    f_decay <- f_prev * exp(-alpha)
    if (event_id[i] != rain_prev && !is.na(f_start[i])) {
      f[i] <- max(f_start[i], f_decay)
    } else {
      f[i] <- f_decay
    }
    f_prev <- f[i]
    rain_prev <- event_id[i]
  }
  
  pmin(1, pmax(0, f))
}

E_pred_dry <- matrix(NA_real_, n_days, nMC)

for (i in seq_len(nMC)) {
  
  f_i <- compute_f_drying(
    env.daily,
    sample_N_dry(),
    sample_alpha(),
    sample_thr()
  )
  
  E_pred_dry[, i] <- PT_evap(
    f_i,
    env.daily$slope.daytime,
    env.daily$psy.daytime,
    env.daily$A_subcanopy_soil_Wm2,
    env.daily$sunlight.seconds
  )
}



############################ Evaluation ################################

make_df <- function(E_pred) {
  tibble(
    Date        = dates_full,
    E_obs_mean  = E_obs_mean_full,
    E_obs_sd    = E_obs_sd_full,
    E_pred_mean = rowMeans(E_pred, na.rm = TRUE),
    E_pred_sd   = apply(E_pred, 1, sd, na.rm = TRUE),
    Eeq_mm      = env.daily$ET0_subcanopy/1.26
  ) %>%
    filter(
      eval_idx,
      is.finite(E_obs_mean),
      E_obs_mean >= 0,
      E_obs_mean <= (env.daily$ET0_subcanopy)
    )
}

df_fsoil <- make_df(E_pred_fsoil)
df_pow   <- make_df(E_pred_pow)
df_accum <- make_df(E_pred_accum)
df_dry   <- make_df(E_pred_dry)


#### Plots

theme_pub <- theme_classic() +
  theme(
    legend.position = "none",
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text  = element_text(size = 10),
    strip.text = element_text(size = 10, face = "bold"),
    strip.background = element_blank(),
    strip.placement = "outside"
  )


make_df_compare <- function(E_pred, eval_idx, E_obs_boot) {
  
  tibble(
    Date        = eval_idx,
    E_pred_mean = apply(E_pred, 1, median, na.rm = TRUE),
    E_pred_sd   = apply(E_pred, 1, sd,     na.rm = TRUE),
    E_obs_mean  = rowMeans(E_obs_boot, na.rm = TRUE),
    E_obs_sd    = apply(E_obs_boot, 1, sd, na.rm = TRUE)
  ) %>%
    filter(
      is.finite(E_obs_mean),
      is.finite(E_pred_mean)
    )
}


make_uncert_label <- function(df, show_obs = TRUE) {
  
  obs_sd_mean <- mean(df$E_obs_sd,  na.rm = TRUE)
  mod_sd_mean <- mean(df$E_pred_sd, na.rm = TRUE)
  
  obs_rel_unc <- 100 * obs_sd_mean / mean(df$E_obs_mean,  na.rm = TRUE)
  mod_rel_unc <- 100 * mod_sd_mean / mean(df$E_pred_mean, na.rm = TRUE)
  
  if (show_obs) {
    paste(
      paste0("Obs. SD (mean) = ", round(obs_sd_mean, 3)),
      sprintf("Obs. uncert. = %.1f%%", obs_rel_unc),
      paste0("Pred. SD (mean) = ", round(mod_sd_mean, 3)),
      sprintf("Pred. uncert. = %.1f%%", mod_rel_unc),
      sep = "\n"
    )
  } else {
    paste(
      paste0("Pred. SD (mean) = ", round(mod_sd_mean, 3)),
      sprintf("Pred. uncert. = %.1f%%", mod_rel_unc),
      sep = "\n"
    )
  }
}


plot_BMC <- function(df, lbl_block) {
  
  lim_max <- max(
    df$E_obs_mean + df$E_obs_sd,
    df$E_pred_mean + df$E_pred_sd,
    na.rm = TRUE
  )
  
  ggplot(df, aes(x = E_obs_mean, y = E_pred_mean)) +
    
    # 1:1 line
    geom_abline(
      intercept = 0,
      slope = 1,
      linetype = "dashed",
      linewidth = 0.6,
      color = "grey40"
    ) +
    geom_point(
      aes(color = model),   
      shape = 21,
      size = 0.5,
      fill = "white",
      alpha = 0.6
    )   + 
    
    
    # MODEL uncertainty (vertical) — always drawn
    geom_errorbar(
      aes(
        ymin = E_pred_mean - E_pred_sd,
        ymax = E_pred_mean + E_pred_sd
      ),
      width = 0,
      linewidth = 0.2,
      alpha = 0.25,
      color = "#8172B3"
    ) +
    
    # OBS uncertainty (horizontal) — ALWAYS drawn (incl. first plot)
    geom_errorbarh(
      aes(
        xmin = E_obs_mean - E_obs_sd,
        xmax = E_obs_mean + E_obs_sd
      ),
      height = 0,
      linewidth = 0.2,
      alpha = 0.4,
      color = "#CCB974"
    ) +
    scale_color_manual(values = c(
      fsoil = "#55A868",
      pow   = "#DD8452",
      accum = "#937860",
      dry   = "#4C72B0"
    ))+
    
    # annotation
    annotate(
      "text",
      x = 0,
      y = lim_max,
      hjust = 0,
      vjust = 1.1,
      size = 1.5,
      label = lbl_block
    ) +
    
    scale_x_continuous(limits = c(0, lim_max)) +
    scale_y_continuous(limits = c(0, lim_max)) +
    
    theme_pub
}


df_E_compare_fsoil <- make_df_compare(E_pred_fsoil, eval_idx, E_obs_boot)
df_E_compare_pow   <- make_df_compare(E_pred_pow,   eval_idx, E_obs_boot)
df_E_compare_accum <- make_df_compare(E_pred_accum, eval_idx, E_obs_boot)
df_E_compare_dry   <- make_df_compare(E_pred_dry,   eval_idx, E_obs_boot)
lbl_fsoil <- make_uncert_label(df_E_compare_fsoil, show_obs = TRUE)
lbl_pow   <- make_uncert_label(df_E_compare_pow,   show_obs = FALSE)
lbl_accum <- make_uncert_label(df_E_compare_accum, show_obs = FALSE)
lbl_dry   <- make_uncert_label(df_E_compare_dry,   show_obs = FALSE)


df_E_compare_fsoil$model <- "fsoil"
df_E_compare_pow$model   <- "pow"
df_E_compare_accum$model <- "accum"
df_E_compare_dry$model   <- "dry"


BMC_fsoil <- plot_BMC(df_E_compare_fsoil, lbl_fsoil)
BMC_pow   <- plot_BMC(df_E_compare_pow,   lbl_pow)
BMC_accum <- plot_BMC(df_E_compare_accum, lbl_accum)
BMC_dry   <- plot_BMC(df_E_compare_dry,   lbl_dry)


Fig_BMC <- ggarrange(
  plotlist = list(
    BMC_fsoil + theme(plot.margin = margin(2,2,2,2)),
    BMC_pow   + theme(plot.margin = margin(2,2,2,2)),
    BMC_accum + theme(plot.margin = margin(2,2,2,2)),
    BMC_dry   + theme(plot.margin = margin(2,2,2,2))
  ),
  nrow = 1,
  ncol = 4
)

Fig_BMC_labelled <- annotate_figure(
  Fig_BMC,
  bottom = text_grob(
    expression(Evaporation[observed] ~ "[mm day"^{-1}*"]"),
    size = 8
  ),
  left = text_grob(
    expression(Evaporation[estimated] ~ "[mm day"^{-1}*"]"),
    rot = 90,
    size = 8
  )
)

Fig_BMC_labelled


