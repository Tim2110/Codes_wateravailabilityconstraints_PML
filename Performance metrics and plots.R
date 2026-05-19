
##### Calculate performance metrics

clean_pairs <- function(obs, sim) {
  
  ok <- complete.cases(obs, sim)
  
  tibble(
    obs = obs[ok],
    sim = sim[ok]
  )
}

compute_metrics <- function(obs, sim) {
  
  df <- clean_pairs(obs, sim)
  
  if (nrow(df) < 3 ||
      sd(df$obs) == 0 ||
      mean(df$obs) == 0) {
    
    return(tibble(
      RMSE  = NA_real_,
      MAE   = NA_real_,
      KGE   = NA_real_,
      r     = NA_real_,
      alpha = NA_real_,
      beta  = NA_real_
    ))
  }
  
  r <- cor(df$obs, df$sim)
  
  alpha <- sd(df$sim) / sd(df$obs)
  beta  <- mean(df$sim) / mean(df$obs)
  
  KGE <- 1 - sqrt(
    (r - 1)^2 +
      (alpha - 1)^2 +
      (beta - 1)^2
  )
  
  tibble(
    RMSE  = Metrics::rmse(df$obs, df$sim),
    MAE   = Metrics::mae(df$obs, df$sim),
    KGE   = KGE,
    r     = r,
    alpha = alpha,
    beta  = beta
  )
}

extract_sma <- function(obs, sim) {
  
  df <- clean_pairs(obs, sim)
  
  if (nrow(df) < 3) {
    return(tibble(
      slope = NA_real_,
      intercept = NA_real_
    ))
  }
  
  fit <- smatr::sma(sim ~ obs, data = df)
  
  tibble(
    slope = coef(fit)[2],
    intercept = coef(fit)[1]
  )
}




# Plotting observed vs estimated

MODELS <- c("Control", "Linear", "power", "Zhang", "drying")

model_labels <- c(
  Control = "italic(Control)",
  Linear  = "italic(f[SWC-linear])",
  power   = "italic(f[SWC-power])",
  Zhang   = "italic(f[Zhang])",
  drying  = "italic(f[drying])"
)

prepare_plot_data <- function(df,
                              obs_var,
                              sim_prefix,
                              models = MODELS) {
  
  bind_rows(lapply(models, function(m) {
    
    sim_var <- paste0(sim_prefix, m)
    
    tibble(
      obs   = df[[obs_var]],
      sim   = df[[sim_var]],
      Model = m
    )
  }))
}

plot_data <- prepare_plot_data(
  df = data,
  obs_var = "Observation",   # adjust for transpiration or evaporation
  sim_prefix = "Estimation_"   # adjust for transpiration or evaporation
) %>%
  mutate(
    obs = obs / 1000,
    Model = factor(Model, levels = MODELS)
  )


compute_sma <- function(df) {
  
  df %>%
    filter(is.finite(obs), is.finite(sim)) %>%
    group_by(Model) %>%
    group_modify(~ {
      
      fit <- sma(sim ~ obs, data = .x)
      
      tibble(
        slope     = coef(fit)[2],
        intercept = coef(fit)[1],
        r2        = cor(.x$obs, .x$sim)^2
      )
    }) %>%
    ungroup()
}


lims <- range(c(plot_data$obs, plot_data$sim), na.rm = TRUE)

sma_stats <- compute_sma(plot_data) %>%
  mutate(
    x = lims[1] + 0.03 * diff(lims),
    y = lims[2] - 0.03 * diff(lims),
    label = sprintf(
      "%.2f + %.2fx\nR² = %.2f",
      intercept, slope, r2
    )
  )


theme_pub <- theme_classic() +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10)
  )

plot_model_performance <- function(plot_data,
                                   sma_stats,
                                   xlab,
                                   ylab) {
  
  ggplot(plot_data, aes(obs, sim)) +
    
    geom_point(
      aes(colour = Model),
      shape = 21,
      fill = "white",
      size = 0.7,
      alpha = 0.6
    ) +
    
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed",
      colour = "grey40"
    ) +
    
    geom_abline(
      data = sma_stats,
      aes(slope = slope, intercept = intercept),
      linewidth = 0.6
    ) +
    
    geom_text(
      data = sma_stats,
      aes(x = x, y = y, label = label),
      hjust = 0,
      vjust = 1,
      size = 3.5
    ) +
    
    facet_wrap(
      ~Model,
      labeller = labeller(
        Model = as_labeller(model_labels, label_parsed)
      )
    ) +
    
    scale_x_continuous(limits = lims) +
    scale_y_continuous(limits = lims) +
    
    scale_colour_manual(values = c(
      Leuning = "grey60",
      Linear  = "#55A868",
      power   = "#DD8452",
      accum   = "#937860",
      drying  = "#4C72B0"
    )) +
    
    labs(
      x = xlab,
      y = ylab
    ) +
    
    theme_pub
}



### plot to display grid search for parameters of fdrying

plot_ly(
  data,
  x = ~N_dry,
  y = ~alpha,
  z = ~Pmin,
  type = "scatter3d",
  mode = "markers",
  marker = list(
    color = ~MAE,
    size = ~(1/MAE)/2500,
    colorscale = "Viridis",
    cmin = 5e-5,
    cmax = 1.2e-4,
    colorbar = list(
      title = list(text = "MAE", side = "bottom"),
      orientation = "h", 
      thickness=15,
      x = 0.5,             
      xanchor = "center",
      y = -0.2,           
      
      len = 0.6,  
      tickformat = ".1e"
    )
  )
) %>%
  layout(
    scene = list(
      xaxis = list(title = "N"),
      yaxis = list(
        title = "α",
        tickvals = c(0.04, 0.08, 0.12, 0.16)
      ),
      zaxis = list(
        title = "P<sub>min</sub>",
        tickvals = c(0.1, 0.3, 0.5, 1)
      )
    )
  )
