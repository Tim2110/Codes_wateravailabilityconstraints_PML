
# Determine daily canopy conductance from rearranged PML, use dataset "Mopane_Transpiration_data.csv"


kQ = 0.1
h = 4.3
vkc = 0.4
dis= 0.66*h
zom=0.123*h
zov=0.1*zom 
zr= 10 
cp <- 1013
lambda_J <- 2.45e6



data <- data %>%
  mutate(
    Transpiration_kg_m2_s = Mean_Transpiration_daytime_gm2canopy / 1000 / sunlight.seconds,
    Ga = (vkc^2 * Wind_speed_ms) / (log((zr - dis) / zom) * log((zr - dis) / zov)) , 
    lambdaE_Wm2 = Transpiration_kg_m2_s * lambda_J, # W/m2
    numerator   = lambdaE_Wm2 * psy.daytime * Ga,
    denominator = slope.daytime * A_canopy_Wm2 +
      air.density.daytime * cp * mean.VPD.daytime * Ga -
      lambdaE_Wm2 * (slope.daytime + psy.daytime),
    Gc = numerator / denominator,
    PET_Wm2 = (slope.daytime * A_canopy_Wm2 +
                 air.density.daytime * cp * mean.VPD.daytime * Ga) /
      (slope.daytime + psy.daytime),
    PET_mm_day = PET_Wm2 * sunlight.seconds / lambda_J
  )

#-----------------------------------------------------------------------------------------------
# ------------------------------------------Model Optimization----------------------------------
# ----------------------------------------------------------------------------------------------


# One code per water availability constrain functions, applicable to each time period separately 



## ---------------- Control - Not accounting for water availability constraints -----------------------


Gc_model_Control <- function(PAR, VPD, LAI_canopy,
                             Gcmax, D50,
                             Q50 = 30, kQ = 0.1) {
  
  f_PAR <- kQ * log((PAR + Q50) /
                      (PAR * exp(-kQ * LAI_canopy) + Q50))
  
  f_VPD <- 1 / (1 + VPD / D50)
  
  Gcmax * f_PAR * f_VPD
}



# Parameter optimization

fit_Control <- function(data, seed = 1234,
                        start = c(1.2e-03, 1.5),
                        bounds = matrix(c(
                          1e-5, 5e-1,   
                          0.2,  3       
                        ), ncol = 2, byrow = TRUE)) {
  
  cost_function <- function(par) {
    
    Gc_est <- Gc_model_Control(
      PAR        = data$PAR_Wm2_sunlight,
      VPD        = data$mean.VPD.daytime,
      LAI_canopy = data$LAI_canopy,
      Gcmax      = par[1],
      D50        = par[2]
    )
    
    mean(abs(Gc_est - data$Gc), na.rm = TRUE)
  }
  
  set.seed(seed)
  
  # Global optimization
  opt_global <- genoud(
    fn = cost_function,
    nvars = 2,
    starting.values = start,
    Domains = bounds,
    pop.size = 100,
    max.generations = 50,
    print.level = 0
  )
  
  # Local refinement
  opt_local <- optim(
    par    = opt_global$par,
    fn     = cost_function,
    method = "BFGS"
  )
  
  pars <- opt_local$par
  
  # Add predictions to dataset
  data$Gc_pred_Control <- Gc_model_Control(
    PAR        = data$PAR_Wm2_sunlight,
    VPD        = data$mean.VPD.daytime,
    LAI_canopy = data$LAI_canopy,
    Gcmax      = pars[1],
    D50        = pars[2]
  )
  
  list(
    parameters = c(Gcmax = pars[1], D50 = pars[2]),
    data = data
  )
}


result <- fit_Control(data)
result$parameters
data <- result$data



# ---------------------------------------fSWC_linear ----------------------------------------------


Gc_model_fSWC_linear <- function(PAR, VPD, LAI_canopy,
                                 Gcmax, D50, f_soil_tree,
                                 Q50 = 30, kQ = 0.1) {
  
  f_PAR  <- kQ * log((PAR + Q50) /
                       (PAR * exp(-kQ * LAI_canopy) + Q50))
  
  f_VPD  <- 1 / (1 + VPD / D50)
  
  Gcmax * f_PAR * f_VPD * f_soil_tree
}



calc_fSWC_linear <- function(RWC, theta_min, theta_max) {
  
  fSWC_linear <- (RWC - theta_min) / (theta_max - theta_min)
  
  pmin(pmax(fSWC_linear, 0), 1)
}


fit_fSWC_linear <- function(data, theta_min, theta_max,
                            seed = 1234) {
  

  data$f_soil_tree <- calc_fSWC_linear(
    RWC       = data$RWC.tree.complete,
    theta_min = theta_min,
    theta_max = theta_max
  )
  
  cost_function <- function(par) {
    
    Gc_est <- Gc_model_fSWC_linear(
      PAR          = data$PAR_Wm2_sunlight,
      VPD          = data$mean.VPD.daytime,
      LAI_canopy   = data$LAI_canopy,
      Gcmax        = par[1],
      D50          = par[2],
      f_soil_tree  = data$f_soil_tree
    )
    
    mean(abs(Gc_est - data$Gc), na.rm = TRUE)
  }
  
  set.seed(seed)
  
  # Global optimization
  opt_global <- genoud(
    fn = cost_function,
    nvars = 2,
    starting.values = c(1.2e-03, 1.5),
    Domains = matrix(c(
      1e-5, 5e-1,
      0.2, 3
    ), ncol = 2, byrow = TRUE),
    pop.size = 100,
    max.generations = 50,
    print.level = 0
  )
  
  # Local refinement
  opt_local <- optim(
    par    = opt_global$par,
    fn     = cost_function,
    method = "BFGS"
  )
  
  pars <- opt_local$par
  
  # Predicted conductance
  data$Gc_pred_fSWC_linear <- Gc_model_fSWC_linear(
    PAR          = data$PAR_Wm2_sunlight,
    VPD          = data$mean.VPD.daytime,
    LAI_canopy   = data$LAI_canopy,
    Gcmax        = pars[1],
    D50          = pars[2],
    f_soil_tree  = data$f_soil_tree
  )
  
  list(
    parameters = c(Gcmax = pars[1], D50 = pars[2]),
    data = data
  )
}



result <- fit_fSWC_linear(
  data        = data,
  theta_min   = # year specific (*5 because over 50 cm)
    theta_max   = # year specifc (*5 because over 50 cm)
    seed        = 1240
)

result$parameters

data <- result$data





# ------------------------------------- fSWC_power ------------------------------------------------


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




calc_fsoil <- function(RWC, theta_min, theta_max) {
  pmin(pmax((RWC - theta_min) / (theta_max - theta_min), 0), 1)
}



fit_power <- function(data, theta_min, theta_max, seed = 1241) {
  

  data$f_soil_tree <- calc_fsoil(
    data$RWC.tree.complete, theta_min, theta_max
  )
  
  cost_function <- function(par) {
    
    Gc_est <- Gc_model_power(
      PAR        = data$PAR_Wm2_sunlight,
      VPD        = data$mean.VPD.daytime,
      theta_s    = data$f_soil_tree,
      LAI_canopy = data$LAI_canopy,
      Gcmax      = par[1],
      D50        = par[2],
      p          = par[3]
    )
    
    mean(abs(Gc_est - data$Gc), na.rm = TRUE)
  }
  
  set.seed(seed)
  
  opt_global <- genoud(
    fn = cost_function,
    nvars = 3,
    starting.values = c(1.2e-03, 1.5, 3),
    Domains = matrix(c(
      1e-5, 5e-1,
      0.2,  3,
      0.5,  8
    ), ncol = 2, byrow = TRUE),
    pop.size = 100,
    max.generations = 50,
    print.level = 0
  )
  
  opt_local <- optim(
    par = opt_global$par,
    fn  = cost_function,
    method = "BFGS"
  )
  
  pars <- opt_local$par
  
  data$Gc_pred_power <- Gc_model_power(
    PAR        = data$PAR_Wm2_sunlight,
    VPD        = data$mean.VPD.daytime,
    theta_s    = data$f_soil_tree,
    LAI_canopy = data$LAI_canopy,
    Gcmax      = pars[1],
    D50        = pars[2],
    p          = pars[3]
  )
  
  list(
    parameters = c(Gcmax = pars[1], D50 = pars[2], p = pars[3]),
    data = data
  )
}



results   <- fit_power(data, theta_min = ,   theta_max = ) # year specific (*5 because over 50 cm)

result$parameters
data <- result$data




# ------------------------------------------ fZhang ---------------------------------------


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



make_cost_Zhang <- function(df) {
  
  function(par) {
    
    Gc_est <- Gc_model_Zhang(
      PAR     = df$PAR_Wm2_sunlight,
      VPD     = df$mean.VPD.daytime,
      LAI     = df$LAI_canopy,
      Gcmax   = par[1],
      D50     = par[2],
      f_Zhang = df$f_Zhang
    )
    
    mean(abs(Gc_est - df$Gc), na.rm = TRUE)
  }
}


metrics_Zhang <- function(obs, pred, ok) {
  
  ok <- is.finite(obs) & is.finite(pred) & ok
  
  obs  <- obs[ok]
  pred <- pred[ok]
  
  if (length(obs) < 5) {
    return(tibble(MAD = NA, RMSD = NA, R2 = NA))
  }
  
  tibble(
    MAD  = mean(abs(pred - obs)),
    RMSD = sqrt(mean((pred - obs)^2)),
    R2   = 1 - sum((pred - obs)^2) / sum((obs - mean(obs))^2)
  )
}



fit_Zhang <- function(data, Ns = 1:25, seed = 1299) {
  
  set.seed(seed)
  
  res <- purrr::map_dfr(Ns, function(N) {
    
    df <- calc_fZhang(data, N)
    cost_fun <- make_cost_Zhang(df)
    
    opt <- genoud(
      fn = cost_fun,
      nvars = 2,
      starting.values = c(1e-3, 1.5),
      Domains = matrix(c(
        1e-5, 5e-1,
        0.2,  3
      ), ncol = 2, byrow = TRUE),
      pop.size = 80,
      max.generations = 30,
      print.level = 0
    )
    
    pars <- opt$par
    
    pred <- Gc_model_Zhang(
      PAR     = df$PAR_Wm2_sunlight,
      VPD     = df$mean.VPD.daytime,
      LAI     = df$LAI_canopy,
      Gcmax   = pars[1],
      D50     = pars[2],
      f_Zhang = df$f_Zhang
    )
    
    tibble(
      N_acc = N,
      Gcmax = pars[1],
      D50   = pars[2]
    ) %>%
      bind_cols(metrics_Zhang(df$Gc, pred, df$full_window))
  })
  
  # Pareto filter
  pareto <- res %>%
    rowwise() %>%
    mutate(
      dominated = any(
        res$MAD  <= MAD &
          res$RMSD <= RMSD &
          res$R2   >= R2 &
          (res$MAD < MAD | res$RMSD < RMSD | res$R2 > R2)
      )
    ) %>%
    ungroup() %>%
    filter(!dominated)
  
  best <- pareto %>% slice_min(MAD, n = 1)
  
  list(
    table = res,
    best_N = best$N_acc,
    pars = c(best$Gcmax, best$D50)
  )
}


results   <- fit_Zhang(data)


predict_Zhang <- function(data, N, pars) {
  
  df <- calc_fZhang(data, N)
  
  df$Gc_pred_Zhang <- Gc_model_Zhang(
    PAR     = df$PAR_Wm2_sunlight,
    VPD     = df$mean.VPD.daytime,
    LAI     = df$LAI_canopy,
    Gcmax   = pars[1],
    D50     = pars[2],
    f_Zhang = df$f_Zhang
  )
  
  df
}


data <- predict_Zhang(data, results$best_N,   results$pars)




# --------------------------------------------- fDrying -------------------------------------------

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


make_cost_function_fT <- function(df) {
  
  fit_mask <- df$full_window 
  
  function(par) {
    Gcmax <- par[1]
    D50   <- par[2]
    
    Q50 <- 30
    kQ  <- 0.1
    
    Gc_est <- tryCatch(
      Gc_model_fT(
        PAR  = df$PAR_Wm2_sunlight,
        VPD  = df$mean.VPD.daytime,
        LAI  = df$LAI_canopy,
        Gcmax = Gcmax,
        Q50   = Q50,
        D50   = D50,
        kQ    = kQ,
        fT    = df$fT
      ),
      error = function(e) rep(NA, nrow(df))
    )
    
    obs <- df$Gc[fit_mask]
    pred <- Gc_est[fit_mask]
    
    mean(abs(pred - obs), na.rm = TRUE)
  }
}


perf_metrics <- function(obs, pred) {
  ok <- is.finite(obs) & is.finite(pred)
  obs <- obs[ok]; pred <- pred[ok]
  
  if (length(obs) < 3)
    return(tibble(MAD=NA, RMSD=NA, R2=NA))
  
  MAD  <- mean(abs(obs - pred))
  RMSD <- sqrt(mean((obs - pred)^2))
  R2   <- 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)
  
  tibble(MAD = MAD, RMSD = RMSD, R2 = R2)
}


Ns          <- 1:25
alphas      <- seq(0.01, 0.2, 0.01)
rain_thresh <- c(0.1, 0.3, 0.5, 1.0)


results <- expand.grid(N_dry = Ns, alpha = alphas, threshold = rain_thresh) %>%
  as_tibble() %>%
  mutate(metrics = pmap(list(N_dry, alpha, threshold), function(N_dry, alpha, thr) {
    
   
    seed_val <- as.integer(1000*N_dry + 10*alpha + thr*100)
    set.seed(seed_val)
    
    df1 <- compute_f_zhang_canopy(data.GC1w, N_dry)
    df2 <- compute_fT_canopy(df1, alpha = alpha, threshold = thr)
    
    cost_fun <- make_cost_function_fT(df2)
    

    opt <- try(
      genoud(
        fn = cost_fun,
        nvars = 2,
        starting.values = c(1e-3, 1.5),
        Domains = matrix(c(
          1e-5, 5e-1,
          0.1, 3
        ), ncol = 2, byrow = TRUE),
        pop.size = 80,
        max.generations = 30,
        print.level = 0
      ),
      silent = TRUE
    )
    
    if (inherits(opt, "try-error"))
      return(tibble(MAD=NA, RMSD=NA, R2=NA))
    

    refined <- optim(
      par = opt$par,
      fn = cost_fun,
      method = "BFGS"
    )
    
    params <- refined$par   
    
# Predictions
    Gc_pred <- Gc_model_fT(
      PAR = df2$PAR_Wm2_sunlight,
      VPD = df2$mean.VPD.daytime,
      LAI = df2$LAI_canopy,
      Gcmax = params[1],
      Q50 = 30,
      D50 = params[2],
      kQ = 0.1,
      fT = df2$fT
    )
    
    perf_metrics(df2$Gc, Gc_pred)
  }))

results <- results %>% unnest_wider(metrics)


results <- results %>%
  mutate(MAD  = round(MAD, 6),
         RMSD = round(RMSD, 6),
         R2   = round(R2, 2))

pareto_results <- pareto_filter(results)


best_parameters <- pareto_results %>% filter(MAD == min(MAD, na.rm = TRUE))
print(best_parameters)


best_N         <- best_parameters$N_dry[1]
best_alpha     <-  best_parameters$alpha[1]
best_threshold <- best_parameters$threshold[1]



df_final <- compute_f_zhang_canopy(data, best_N)
df_final <- compute_fT_canopy(df_final, alpha = best_alpha, threshold = best_threshold)

cost_fun_final <- make_cost_function_fT(df_final)

set.seed(1405)

opt_final <- genoud(
  fn = cost_fun_final,
  nvars = 2,
  starting.values = c(1e-3, 1.5),
  Domains = matrix(c(
    1e-5, 5e-1,
    0.2,  3
  ), ncol = 2, byrow = TRUE),
  pop.size = 200,
  max.generations = 50,
  print.level = 2
)

best <- opt_final$par

refined <- optim(
  par = best,
  fn = cost_fun_final,
  method = "BFGS"
)

Gcmax_opt_drying <- refined$par[1]
D50_opt_drying   <- refined$par[2]


data <- df_final %>%
  mutate(
    Gc_pred_fT = Gc_model_fT(
      PAR = PAR_Wm2_sunlight,
      VPD = mean.VPD.daytime,
      LAI = LAI_canopy,
      Gcmax = Gcmax_opt_drying,
      Q50 = 30,
      D50 = D50_opt_drying,
      kQ = 0.1,
      fT = fT
    )
  )
