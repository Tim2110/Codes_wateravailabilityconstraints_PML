library(dplyr)
library(slider)
library(purrr)
library(tidyr)
library(tibble)



lambda <- 2.45e6


# Prepare datasets for subcanopy and intercanopy site 

prepare_evap_data <- function(data,
                              transpiration,
                              start_date,
                              end_date,
                              canopy = c("inter", "sub-canopy")) {
  
  canopy <- match.arg(canopy)
  
  df <- data %>%
    filter(between(Date, start_date, end_date)) %>%
    left_join(transpiration, by = "Date")
  
  if (canopy == "inter") {
    
    df <- df %>%
      mutate(
        obs = Diff.RWC.inter.complete - Transpiration_grass_inter,
        available_energy = A_inter_soil_Wm2,
        rainfall_input = rainfall,
        theta = RWC.inter10,
        max_evap =
          1.26 * (slope.daytime / (slope.daytime + psy.daytime)) *
          A_inter_soil_Wm2 * sunlight.seconds / lambda
      )
    
  } else {
    
    df <- df %>%
      mutate(
        transp_total =
         Transpiration_tree +
          Transpiration_grass_inter,
        
        obs = Diff.RWC.subcanopy.complete - transp_total,
        available_energy = A_subcanopy_soil_Wm2,
        rainfall_input = net_rainfall,
        theta = RWC.subcanopy10,
        max_evap =
          1.26 * (slope.daytime / (slope.daytime + psy.daytime)) *
          A_subcanopy_soil_Wm2 * sunlight.seconds / lambda
      )
  }
  
  df %>%
    mutate(
      obs = ifelse(obs < 0 | obs > max_evap, NA, obs),
      obs=ifelse(Date<"",NA,obs) # adjust to first rai nevent
    )
}


data_inter <- prepare_evap_data(
  data = soilmoisture,
  transpiration = data.transpiration,  
  start_date = "",  # adjust time period
  end_date = "",   # adjust time period
  canopy = "inter"
)


data_subcanopy <- prepare_evap_data(
  data = soilm.ws.both,
  transpiration = data.transpiration,  
  start_date = "",  # adjust time period
  end_date = "",  # adjust time period
  canopy = "sub-canopy"
)


# -----------------------------------------------------------------------------------------------
#------------------ Soil water content functions fSWC_linear and fSWC_power------------------------
#-----------------------------------------------------------------------------------------------------



compute_f_power <- function(theta, theta_min, theta_max, p) {
  
  f_lin <- (theta - theta_min) / (theta_max - theta_min)
  f_lin <- pmin(1, pmax(0, f_lin))
  
  f_pow <- pmin(1, pmax(0, f_lin^p))
  
  return(f_pow)
}


simulate_evap <- function(df, f) {
  
  PT <- (df$slope.daytime / (df$slope.daytime + df$psy.daytime)) *
    df$available_energy
  
  f * PT * df$sunlight.seconds / lambda
}

cost_inter <- function(par, df) {
  
  p <- par[1]
  
  f <- compute_f_power(
    theta = df$theta,
    theta_min = ,   # enter soil moisture threshold 
    theta_max = ,   # enter soil moisture threshold 
    p = p
  )
  
  sim <- simulate_evap(df, f)
  
  mean(abs(sim - df$obs), na.rm = TRUE)
}

cost_subcanopy <- function(par, df) {
  
  p <- par[1]
  
  f <- compute_f_power(
    theta = df$theta,
    theta_min = , # enter soil moisture threshold 
    theta_max = , # enter soil moisture threshold 
    p = p
  )
  
  sim <- simulate_evap(df, f)
  
  mean(abs(sim - df$obs), na.rm = TRUE)
}


opt_inter <- genoud(
  fn = cost_inter,
  nvars = 1,
  starting.values = c(2),
  Domains = matrix(c(0.1, 10), ncol = 2),
  pop.size = 100,
  max.generations = 50,
  print.level = 0,
  df = data_inter
)

p_inter <- opt_inter$par[1]



opt_subcanopy <- genoud(
  fn = cost_subcanopy,
  nvars = 1,
  starting.values = c(1),
  Domains = matrix(c(0.1, 10), ncol = 2),
  pop.size = 100,
  max.generations = 50,
  print.level = 0,
  df = data_subcanopy
)

p_subcanopy <- opt_subcanopy$par[1]


# -----------------------------------------------------------------------------------------------
#------------------ Soil water content functions fZhang and fdrying------------------------
#-----------------------------------------------------------------------------------------------------




# =========================================================
# ZHANG FUNCTION
# =========================================================

# N = total window length
# N = 1 -> today only
# N = 5 -> today + previous 4 days

compute_f_zhang <- function(df, N) {
  
  before_days <- N - 1
  
  df %>%
    arrange(Date) %>%
    mutate(
      
      Eeq = (slope.daytime / (slope.daytime + psy.daytime)) *
        available_energy *
        sunlight.seconds / lambda,
      
      P_accum = slide_dbl(rainfall_input, sum,
                          .before = before_days,
                          .complete = FALSE),
      
      Eeq_accum = slide_dbl(Eeq, sum,
                            .before = before_days,
                            .complete = FALSE),
      
      full_window = slide_lgl(rainfall_input,
                              ~ TRUE,
                              .before = before_days,
                              .complete = TRUE),
      
      f_zhang = ifelse(
        full_window & Eeq_accum > 0,
        pmin(1, P_accum / Eeq_accum),
        NA_real_
      )
    )
}

# =========================================================
# DRYING FUNCTION
# =========================================================

compute_f_drying <- function(df,
                             alpha,
                             threshold) {
  
  df <- df %>%
    arrange(Date) %>%
    
    mutate(
      rain_event =
        rainfall_input > threshold,
      
      event_start =
        rain_event &
        !lag(rain_event, default = FALSE)
    )
  
  
  n <- nrow(df)
  
  f_drying <- rep(NA_real_, n)
  
  current_f <- NA_real_
  days_since_start <- NA_integer_
  previous_f <- NA_real_
  
  
  for (i in seq_len(n)) {
    
    
    # START OF NEW EVENT
    if (isTRUE(df$event_start[i])) {
      
      days_since_start <- 0
      
      current_f <- df$f_zhang[i]
      
      # prevent resetting to lower value
      if (!is.na(previous_f)) {
        
        if (is.na(current_f)) {
          
          current_f <- previous_f
          
        } else {
          
          current_f <- max(current_f,
                           previous_f,
                           na.rm = TRUE)
        }
      }
      
      if (!is.na(current_f)) {
        
        f_drying[i] <-
          pmin(1,
               current_f * exp(-alpha * days_since_start))
        
      } else {
        
        f_drying[i] <- NA_real_
      }
      
      previous_f <- f_drying[i]
      
      next
    }
    
    
    
    # BEFORE FIRST EVENT
    
    if (all(is.na(f_drying[1:(i-1)]))) {
      
      f_drying[i] <- NA_real_
      previous_f  <- f_drying[i]
      
      next
    }
    
    
    # DRYING PHASE
    
    days_since_start <- days_since_start + 1
    
    if (is.na(current_f) && !is.na(previous_f)) {
      current_f <- previous_f
    }
    
    if (!is.na(current_f)) {
      
      f_drying[i] <-
        pmin(1,
             current_f * exp(-alpha * days_since_start))
      
    } else {
      
      f_drying[i] <- NA_real_
    }
    
    previous_f <- f_drying[i]
  }
  
  
  df %>%
    mutate(
      f_drying = f_drying
    )
}



simulate_evap <- function(df,
                          f_col = "f_drying") {
  
  df %>%
    
    mutate(
      
      Es_mm_day =
        .data[[f_col]] *
        (slope.daytime /
           (slope.daytime + psy.daytime)) *
        available_energy *
        sunlight.seconds / lambda
    )
}



# PERFORMANCE METRICS FOR SENSITIVITY ANALYSES


perf_metrics <- function(obs,
                         pred,
                         full_window) {
  
  ok <-
    is.finite(obs) &
    is.finite(pred) &
    (obs > 0) &
    full_window
  
  
  obs  <- obs[ok]
  pred <- pred[ok]
  
  
  if (length(obs) < 3) {
    
    return(
      tibble(
        MAD  = NA_real_,
        RMSD = NA_real_,
        R2   = NA_real_
      )
    )
  }
  
  
  tibble(
    
    MAD =
      mean(abs(obs - pred)),
    
    RMSD =
      sqrt(mean((obs - pred)^2)),
    
    R2 =
      1 - sum((obs - pred)^2) /
      sum((obs - mean(obs))^2)
  )
}



# EVALUATION 

evaluate_combination <- function(data, N, alpha = NULL, threshold = NULL, model = "zhang") {
  
  df1 <- compute_f_zhang(data, N)
  
  # ---------------------------
  # ZHANG ONLY
  # ---------------------------
  if (model == "zhang") {
    
    df2 <- simulate_evap(df1, f_col = "f_zhang")
    
    return(
      perf_metrics(
        obs = df2$obs,
        pred = df2$Es_mm_day,
        full_window = df1$full_window
      )
    )
  }
  
  # ---------------------------
  # DRYING ONLY
  # ---------------------------
  df2 <- compute_f_drying(df1, alpha = alpha, threshold = threshold)
  
  df3 <- simulate_evap(df2, f_col = "f_drying")
  
  perf_metrics(
    obs = df3$obs,
    pred = df3$Es_mm_day,
    full_window = df1$f_zhang_full
  )
}



# GRID SEARCH

grid <- expand.grid(
  N = 1:25,
  alpha = seq(0.01, 0.2, 0.01),
  threshold = c(0.1, 0.3, 0.5, 1)
)


results_zhang <- map_dfr(Ns, function(N) {
  
  evaluate_combination(
    data      = data_subcanopy,   # or data_inter / data_subcanopy
    N         = N,
    alpha     = NULL,
    threshold = NULL
  ) %>%
    mutate(N = N)
})


results_drying <- pmap_dfr(
  grid,
  
  function(N, alpha, threshold) {
    
    evaluate_combination(
      data       = data_subcanopy,
      N          = N,
      alpha      = alpha,
      threshold  = threshold
    ) %>%
      
      mutate(
        N = N,
        alpha = alpha,
        threshold = threshold
      )
  }
)


# PARETO COMPARISON


pareto_filter <- function(df) {
  df %>%
    rowwise() %>%
    mutate(
      dominated = any(
        df$MAD   <= MAD  & 
          df$RMSD  <= RMSD & 
          df$R2    >= R2   & 
          (df$MAD < MAD | df$RMSD < RMSD | df$R2 > R2) # strictly better in at least one
      )
    ) %>%
    ungroup() %>%
    filter(!dominated)
}

pareto_zhang <- pareto_filter(results_zhang)
pareto_drying <- pareto_filter(results_drying)
