# Codes_wateravailabilityconstraints_PML
Contains the codes used to optimize and evaluate water availability constraint functions integrated into the Penman-Monteith-Leuning model. Functions were applied microsite-specifically (sub-canopy vs inter-canopy) and process-specifically (tree transpiration vs soil evaporation) 

Radiation Partitioning: Procedure to partition incoming solar radiation among tree canopy surface, sub-canopy grass surface, 
sub-canopy soil surface, inter-canopy grass surface, and inter-canopy soil surface; accounts for variable leaf area indices, canopy transmissivity, light extinction, albedo, and longwave radiation

Water availability constraint functions tree transpiration: Codes for determining optimal parameters of the soil water content-based functions (fSWC_linear and fSWC_power) and rainfall-based functions (fZhang and fdrying) and for the control without any considertaion for water limitation. 

Water availability constraint functions for soil evaporation. Seperately applicable to sub-canopy soil and inter-canopy soil

Performance metrics and plots: Code to caluclate performance metrics (Kling-Gupta-Efficiency index KGE, mean absolute error, root mean square error) to compare observed with estimated transpiration and evaporation values + code for plotting and SMA regression

3 codes (tree transpiration, sub-canopy soil evaporation, and inter-canopy soil evaporation) perform bootstrapping and monte carlo simulations to account for observational uncertainty and parameter uncertainty.
