
# Solar radiation partitioning with radiation data set



# --- RADIATION CALCULATIONS ----------------------------------------

radiation.data <- radiation.data %>%
  arrange(TIMESTAMP) %>%
  mutate(
    integral_seconds = as.numeric(c(NA, diff(TIMESTAMP)*60)),
    solar.radiation  = pmax(solar.radiation, 0),
    PAR.Wm2          = solar.radiation / 4.57,      # PAR(µmol m⁻² s⁻¹) → W m⁻²
    short.wave.Wm2   = PAR.Wm2 * 2.22,              # PAR = 0.45 * SWR ⇒ SWR = PAR/0.45
    short.wave.MJm2  = short.wave.Wm2 * integral_seconds / 1e6,
    PAR.MJm2         = PAR.Wm2 * integral_seconds / 1e6
  ) %>%
  filter(integral_seconds < 3000)



# --- AGGREGATE DAYTIME VALUES --------------------------------------

radiation.daytime <- radiation.data %>%
  filter(solar.radiation > 1) %>%
  group_by(Date) %>%
  summarise(
    short.wave.daytime.MJm2 = sum(short.wave.MJm2, na.rm = TRUE),
    PAR.daytime.MJm2        = sum(PAR.MJm2, na.rm = TRUE),
    mean.temperature.daytime = mean(air.temperature, na.rm = TRUE),
    max.temperature.daytime  = max(air.temperature, na.rm = TRUE),
    min.temperature.daytime  = min(air.temperature, na.rm = TRUE),
    mean.RH.daytime          = mean(air.humidity, na.rm = TRUE),
    sunlight.seconds         = sum(if_else(solar.radiation > 1, integral_seconds, 0), na.rm = TRUE),
    LAI_canopy               = mean(LAI_canopy, na.rm=T),
    LAI_grass               = mean(LAI_grass, na.rm=T)
  )





# extinction coefficients
k_canopy <- 0.1
k_grass  <- 0.5

radiation.daytime <- radiation.daytime %>%
  mutate(tau_grass_inter = exp(-k_grass * LAI_grass),  # grass transmissivity
         tau_grass_subcanopy = exp(-k_grass * (LAI_grass*1.2)),
         tau_canopy = exp(-k_canopy * LAI_canopy)) # canopy transmissivity


# --- SHORTWAVE RADIATION PARTITION ---------------------------------

albedo_soil   <- 0.15
albedo_canopy <- 0.17
albedo_grass  <- 0.20 

radiation.daytime <- radiation.daytime %>%
  mutate(
    NET.short.wave.daytime.canopy.MJm2 = (1 - tau_canopy) * (1 - albedo_canopy) * short.wave.daytime.MJm2,
    short.wave.daytime.subcanopy.MJm2 = tau_canopy * short.wave.daytime.MJm2, # what goes through canopy
    NET.short.wave.subcanopy.grass.MJm2 = (1 - tau_grass_subcanopy) * (1 - albedo_grass) * short.wave.daytime.subcanopy.MJm2,
    NET.short.wave.subcanopy.soil.MJm2  = tau_grass_subcanopy * (1 - albedo_soil) * short.wave.daytime.subcanopy.MJm2,
    NET.short.wave.inter.grass.MJm2 = (1 - tau_grass_inter) * (1 - albedo_grass) *short.wave.daytime.MJm2,
    NET.short.wave.inter.soil.MJm2  = tau_grass_inter * (1 - albedo_soil) * short.wave.daytime.MJm2
  ) 


# --- VAPOR PRESSURES & TEMPERATURES --------------------------------
radiation.daytime <- radiation.daytime %>%
  mutate(
    es_Tmax.daytime = 0.6108 * exp((17.27 * max.temperature.daytime) / (max.temperature.daytime + 237.3)),
    es_Tmin.daytime = 0.6108 * exp((17.27 * min.temperature.daytime) / (min.temperature.daytime + 237.3)),
    es.daytime = (es_Tmax.daytime + es_Tmin.daytime) / 2,
    ea.daytime = es.daytime * (mean.RH.daytime / 100),
    max.temperature.daytime_K = max.temperature.daytime + 273.16,
    min.temperature.daytime_K = min.temperature.daytime + 273.16
  )


# --- EXTRATERRESTRIAL & CLEAR-SKY RADIATION ------------------------
lat_deg <- -19.4           # Etosha Heights 
lat_rad <- lat_deg * pi/180
elev_m  <- 1100            
sigma   <- 4.903e-9        # MJ m^-2 K^-4 day^-1 (FAO-56)
Gsc     <- 0.0820

radiation.daytime <- radiation.daytime %>%
  mutate(
    DOY = yday(Date),
    dr = 1 + 0.033 * cos(2*pi*DOY/365),
    delta = 0.409 * sin(2*pi*DOY/365 - 1.39),
    ws = acos(pmin(pmax(-tan(lat_rad)*tan(delta), -1), 1)),
    Ra = (24*60/pi) * Gsc * dr *
      (ws*sin(lat_rad)*sin(delta) + cos(lat_rad)*cos(delta)*sin(ws)),
    clear.sky.radiation = (0.75 + 2e-5 * elev_m) * Ra
  )

# --- LONGWAVE RADIATION (FAO-56 style) ------------------------------
radiation.daytime <- radiation.daytime %>%
  mutate(
    cloudiness = short.wave.daytime.MJm2 / clear.sky.radiation,
    NET.long.wave.daytime.MJm2 =
      sigma * ((max.temperature.daytime_K^4 + min.temperature.daytime_K^4) / 2) *
      (0.34 - 0.14 * sqrt(pmax(ea.daytime, 0))) *
      (1.35 * cloudiness - 0.35)
  )


# ----- PARTITION LONGWAVE RADIATION ----------------
radiation.daytime <- radiation.daytime %>%
  mutate(total.SW.tree.MJm2 = NET.short.wave.daytime.canopy.MJm2 + NET.short.wave.subcanopy.grass.MJm2+
           NET.short.wave.subcanopy.soil.MJm2,
         SW_ratio_canopy = NET.short.wave.daytime.canopy.MJm2 / total.SW.tree.MJm2,
         SW_ratio_subcanopy_grass = NET.short.wave.subcanopy.grass.MJm2 / total.SW.tree.MJm2,
         SW_ratio_subcanopy_soil = NET.short.wave.subcanopy.soil.MJm2 / total.SW.tree.MJm2,
         total.SW.inter.MJm2 = NET.short.wave.inter.grass.MJm2 + NET.short.wave.inter.soil.MJm2,
         SW_ratio_inter_grass = NET.short.wave.inter.grass.MJm2 / total.SW.inter.MJm2,
         SW_ratio_inter_soil = NET.short.wave.inter.soil.MJm2 / total.SW.inter.MJm2,
         NET.long.wave.canopy.MJm2 = SW_ratio_canopy * NET.long.wave.daytime.MJm2,
         NET.long.wave.subcanopy.grass.MJm2 = SW_ratio_subcanopy_grass * NET.long.wave.daytime.MJm2,
         NET.long.wave.subcanopy.soil.MJm2 = SW_ratio_subcanopy_soil * NET.long.wave.daytime.MJm2,
         NET.long.wave.inter.grass.MJm2 = SW_ratio_inter_grass * NET.long.wave.daytime.MJm2,
         NET.long.wave.inter.soil.MJm2 = SW_ratio_inter_soil * NET.long.wave.daytime.MJm2
  )



# ----- CALCULATE AVAILABLE ENERGY ----------------
radiation.daytime <- radiation.daytime %>%
  mutate(
    A_canopy_MJm2 = NET.short.wave.daytime.canopy.MJm2 - NET.long.wave.canopy.MJm2,
    A_subcanopy_grass_MJm2 = NET.short.wave.subcanopy.grass.MJm2 - NET.long.wave.subcanopy.grass.MJm2,
    A_subcanopy_soil_MJm2 = NET.short.wave.subcanopy.soil.MJm2 - NET.long.wave.subcanopy.soil.MJm2,
    A_inter_grass_MJm2 = NET.short.wave.inter.grass.MJm2 - NET.long.wave.inter.grass.MJm2,
    A_inter_soil_MJm2 = NET.short.wave.inter.soil.MJm2 - NET.long.wave.inter.soil.MJm2,
    A_canopy_Wm2 = A_canopy_MJm2* 1e6 / sunlight.seconds,
    A_subcanopy_grass_Wm2 = A_subcanopy_grass_MJm2* 1e6 / sunlight.seconds,
    A_subcanopy_soil_Wm2 = A_subcanopy_soil_MJm2* 1e6 / sunlight.seconds,
    A_inter_grass_Wm2 = A_inter_grass_MJm2* 1e6 / sunlight.seconds,
    A_inter_soil_Wm2 = A_inter_soil_MJm2* 1e6 / sunlight.seconds
  )




# --- ATMOSPHERIC PRESSURE & PSYCHROMETRIC CONSTANT -----------------
radiation.daytime$atm_pressure_Pa  <- 101.3 * ((293 - 0.0065 * elev_m) / 293)^5.26 * 1000
radiation.daytime$atm_pressure_kPa <- 101.3 * ((293 - 0.0065 * elev_m) / 293)^5.26



# --- FUNCTIONS FOR SLOPE & PSYCHROMETRIC CONSTANT ------------------
calc_esat_slope <- function(T) {
  esat <- 0.6108 * exp(17.27 * T / (T + 237.3))
  slope.daytime <- (4098 * esat) / ((T + 237.3)^2)
  return(slope.daytime)
}

calc_psy <- function(P) {
  cp <- 0.00103       # MJ/kg°C
  lambda <- 2.45      # MJ/kg
  epsilon <- 0.622
  psy.daytime <- (cp * P) / (epsilon * lambda)
  return(psy.daytime)
}

# --- FINAL RADIATION DAYTIME METRICS -------------------------------
radiation.daytime <- radiation.daytime %>%
  mutate(
    slope.daytime = calc_esat_slope(mean.temperature.daytime),
    psy.daytime   = calc_psy(atm_pressure_kPa),
    air.density.daytime = atm_pressure_Pa / (287.05 * (mean.temperature.daytime + 273.15))
  )