###################################################################################################
####       HBV Model Calibration using Shuffled Complex Evolution SCE algorithm         ###########
####                          Following Teacher's Approach                               ###########
###################################################################################################

# Clear workspace
rm(list=ls())

# Required libraries
library(HBV.IANIGLA)
library(hydroGOF)
library(SoilHyP) # for the SCE-UA optimization

# ============================================================================
# USER INPUT: SET YOUR WORKING DIRECTORY AND CATCHMENT AREA
# ============================================================================
# setwd("~/Studium/Master/04_Semester/Hydrological Modelling/hydrological-modelling/")  # run scripts from the project folder instead
CATCHMENT_AREA_KM2 <- 2827.09  # Your catchment area in km²

# ============================================================================
# 1. DATA LOADING AND PREPROCESSING
# ============================================================================
cat("Loading data...\n")
ts <- read.csv('data/Sieg_upload.csv')  # CHANGE THIS to your file name

# Display data summary
cat("\nData summary:\n")
print(summary(ts))
print(head(ts))

# Convert discharge from m³/s to mm/day
# Formula: Q_mm_d = (Q_m³_s × 86.4) / Catchment_Area_km²
ts$discharge_mm_d <- (ts$discharge_m3_s * 86.4) / CATCHMENT_AREA_KM2

cat("\nDischarge converted to mm/day:\n")
print(summary(ts$discharge_mm_d))

# Convert date string to proper date format
ts$date <- as.Date(ts$date, format = "%Y-%m-%d")

# ============================================================================
# 2. PERIOD SELECTION
# ============================================================================
# Find indices for different periods
warmup_start <- which(ts$date == as.Date("1965-01-01"))
warmup_end <- which(ts$date == as.Date("1975-12-31"))

cal_start <- which(ts$date == as.Date("1976-01-01"))
cal_end <- which(ts$date == as.Date("1995-12-31"))

val_start <- which(ts$date == as.Date("1996-01-01"))
val_end <- which(ts$date == as.Date("2010-12-31"))

# Check if all periods exist
if (length(warmup_start) == 0 | length(cal_start) == 0 | length(val_start) == 0) {
  cat("WARNING: One or more periods not found in data!\n")
  cat("Data range:", min(ts$date), "to", max(ts$date), "\n")
  cat("Warmup period 1965-1975: ", length(warmup_start) > 0, "\n")
  cat("Calibration period 1976-1995: ", length(cal_start) > 0, "\n")
  cat("Validation period 1996-2010: ", length(val_start) > 0, "\n")
}

cat("\nPeriod indices:\n")
cat("Warmup: rows", warmup_start, "to", warmup_end, "\n")
cat("Calibration: rows", cal_start, "to", cal_end, "\n")
cat("Validation: rows", val_start, "to", val_end, "\n")

# ============================================================================
# 3. HBV MODEL FUNCTION
# ============================================================================
cat("\nSetting up HBV model function...\n")

hbv_lumped <- function(basin, 
                       param_snow,
                       param_soil,
                       param_routing,
                       param_tf, 
                       init_snow = 0,
                       init_soil = 0,
                       init_routing = c(0, 0)){
  
  # Snow module
  snow_module <- SnowGlacier_HBV(
    model = 1, 
    inputData = as.matrix(basin[, c('temperature_mean', 'precipitation_mm')]),      
    initCond = c(init_snow, 2), 
    param = c(1, param_snow)
  )
  
  # Soil module
  soil_module <- Soil_HBV(
    model = 1,
    inputData = cbind(snow_module[, "Total"], basin$pet_mm),
    initCond = c(init_soil, 1),
    param = param_soil
  )
  
  # Routing module
  routing_module <- Routing_HBV(
    model = 3,  # 3 buckets and 2 outlets
    lake = FALSE,
    inputData = as.matrix(soil_module[, "Rech"]),
    initCond = init_routing, 
    param = param_routing
  )
  
  # Transfer function module
  tf_module <- UH(
    model = 1,
    Qg = routing_module[, "Qg"],
    param = param_tf
  )
  
  out <- round(tf_module, 2)
  return(out)
}

# ============================================================================
# 4. PARAMETER SETUP - HBV PARAMETERS WITH RANGES
# ============================================================================
cat("Defining HBV parameters and their ranges...\n")

# Snow routine
TT <- 1                  # [deg C] threshold temperature
TTmin <- -2.5
TTmax <- 2.5

TR <- 2                  # [deg C] melt threshold
TRmin <- -2.5
TRmax <- 2.5

FM <- 5                  # [mm/deg C/day] degree-day-factor
FMmin <- 0.5 
FMmax <- 5 

# Soil routine
FC <- 50                 # [mm] field capacity
FCmin <- 50
FCmax <- 700

BETA <- 6                # [-] shape parameter
BETAmin <- 1
BETAmax <- 6

LP <- 0.3                # [-] reduction parameter for ET
LPmin <- 0.3
LPmax <- 1

# Routing routine
K0 <- 0.05               # [1/day] topsoil recession
K0min <- 0.05
K0max <- 0.99

K1 <- 0.01               # [1/day] subsoil recession
K1min <- 0.01
K1max <- 0.8

K2 <- 0.001              # [1/day] groundwater recession
K2min <- 0.001
K2max <- 0.15

UZL <- 0.1               # [mm] quick outflow threshold
UZLmin <- 0
UZLmax <- 100

PERC <- 0.015            # [mm/day] percolation
PERCmin <- 0
PERCmax <- 6

# Transfer function
BMAX <- 1.5              # [day] weighting function length
BMAXmin <- 1
BMAXmax <- 3

# Initial parameter vector
x_init <- c(TR, TT, FM, FC, LP, BETA, K0, K1, K2, UZL, PERC, BMAX)
param_names <- c("TR", "TT", "FM", "FC", "LP", "BETA", "K0", "K1", "K2", "UZL", "PERC", "BMAX")

cat("\nInitial parameter values:\n")
print(data.frame(Parameter = param_names, Value = x_init))

# ============================================================================
# 5. TEST INITIAL MODEL PERFORMANCE
# ============================================================================
cat("\n\nTesting initial model performance...\n")

streamflow_init <- hbv_lumped(
  basin = ts, 
  param_snow = c(x_init[1], x_init[2], x_init[3]),
  param_soil = c(x_init[4], x_init[5], x_init[6]),
  param_routing = c(x_init[7], x_init[8], x_init[9], x_init[10], x_init[11]),
  param_tf = x_init[12]
)

# Performance for calibration period
KGE_init <- KGE(sim = streamflow_init[cal_start:cal_end], obs = ts[cal_start:cal_end, "discharge_mm_d"])
NSE_init <- NSE(sim = streamflow_init[cal_start:cal_end], obs = ts[cal_start:cal_end, "discharge_mm_d"])

cat("Initial model performance (calibration period):\n")
cat("KGE =", round(KGE_init, 3), "\n")
cat("NSE =", round(NSE_init, 3), "\n")

# ============================================================================
# 6. OBJECTIVE FUNCTION FOR OPTIMIZATION
# ============================================================================
cat("\n\nDefining objective function (NSE)...\n")

OBJ <- function(x) {
  # Model constraints: K0 > K1 > K2 and UZL > PERC
  if (x[7] > x[8] && x[8] > x[9] && x[10] > x[11]) {
    streamflow <- hbv_lumped(
      basin = ts, 
      param_snow = c(x[1], x[2], x[3]),
      param_soil = c(x[4], x[5], x[6]),
      param_routing = c(x[7], x[8], x[9], x[10], x[11]),
      param_tf = x[12]
    )
    
    # Return NSE (will be maximized by SCEoptim with fnscale=-1)
    NSE(sim = streamflow[cal_start:cal_end], obs = ts[cal_start:cal_end, "discharge_mm_d"])
    
  } else {
    -1  # Penalize constraint violations
  }
}

# ============================================================================
# 7. AUTOMATED CALIBRATION WITH SCE-UA
# ============================================================================
cat("\n\n=== STARTING AUTOMATED CALIBRATION ===\n")
cat("Algorithm: Shuffled Complex Evolution (SCE-UA)\n")
cat("Objective Function: NSE (to be maximized)\n")
cat("Number of parameters: 12\n")

calibration_start_time <- Sys.time()

calNSE <- SCEoptim(
  FUN = OBJ, 
  par = x_init, 
  lower = c(TRmin, TTmin, FMmin, FCmin, LPmin, BETAmin, K0min, K1min, K2min, UZLmin, PERCmin, BMAXmin),
  upper = c(TRmax, TTmax, FMmax, FCmax, LPmax, BETAmax, K0max, K1max, K2max, UZLmax, PERCmax, BMAXmax),
  control = list(
    ncomplex = 24,           # Number of complexes (proportional to dimensionality)
    initsample = "random",   # Random initial sampling
    trace = 1,               # Print progress
    fnscale = -1,            # Maximize (not minimize)
    returnpop = TRUE         # Save all evaluated parameter sets
  )
)

calibration_time <- difftime(Sys.time(), calibration_start_time, units = "mins")
cat("\n\nCalibration completed in", round(calibration_time, 2), "minutes\n")

# ============================================================================
# 8. EXTRACT AND DISPLAY CALIBRATED PARAMETERS
# ============================================================================
cat("\n\n=== CALIBRATION RESULTS ===\n")

x_cal <- calNSE$par

cat("\nOptimized parameters:\n")
print(data.frame(
  Parameter = param_names,
  Initial = x_init,
  Calibrated = x_cal,
  Change_percent = ((x_cal - x_init) / x_init * 100)
))

# Parameter ranges
ranges <- c(TRmax-TRmin, TTmax-TTmin, FMmax-FMmin, FCmax-FCmin, LPmax-LPmin, BETAmax-BETAmin,
            K0max-K0min, K1max-K1min, K2max-K2min, UZLmax-UZLmin, PERCmax-PERCmin, BMAXmax-BMAXmin)

cat("\nParameter position within normalized range:\n")
mins <- c(TRmin, TTmin, FMmin, FCmin, LPmin, BETAmin, K0min, K1min, K2min, UZLmin, PERCmin, BMAXmin)
normalized <- (x_cal - mins) / ranges
print(data.frame(Parameter = param_names, Normalized_position = round(normalized, 3)))

# ============================================================================
# 9. MODEL VALIDATION
# ============================================================================
cat("\n\n=== MODEL VALIDATION ===\n")

# Run model with calibrated parameters
streamflow_cal <- hbv_lumped(
  basin = ts, 
  param_snow = c(x_cal[1], x_cal[2], x_cal[3]),
  param_soil = c(x_cal[4], x_cal[5], x_cal[6]),
  param_routing = c(x_cal[7], x_cal[8], x_cal[9], x_cal[10], x_cal[11]),
  param_tf = x_cal[12]
)

# Calibration period performance
KGE_cal <- KGE(sim = streamflow_cal[cal_start:cal_end], obs = ts[cal_start:cal_end, "discharge_mm_d"])
NSE_cal <- NSE(sim = streamflow_cal[cal_start:cal_end], obs = ts[cal_start:cal_end, "discharge_mm_d"])
RMSE_cal <- sqrt(mean((streamflow_cal[cal_start:cal_end] - ts[cal_start:cal_end, "discharge_mm_d"])^2))
BIAS_cal <- mean(streamflow_cal[cal_start:cal_end] - ts[cal_start:cal_end, "discharge_mm_d"])

cat("CALIBRATION PERIOD (1976-1995):\n")
cat("  KGE  =", round(KGE_cal, 3), "\n")
cat("  NSE  =", round(NSE_cal, 3), "\n")
cat("  RMSE =", round(RMSE_cal, 3), "mm/day\n")
cat("  BIAS =", round(BIAS_cal, 3), "mm/day\n")

# Validation period performance
KGE_val <- KGE(sim = streamflow_cal[val_start:val_end], obs = ts[val_start:val_end, "discharge_mm_d"])
NSE_val <- NSE(sim = streamflow_cal[val_start:val_end], obs = ts[val_start:val_end, "discharge_mm_d"])
RMSE_val <- sqrt(mean((streamflow_cal[val_start:val_end] - ts[val_start:val_end, "discharge_mm_d"])^2))
BIAS_val <- mean(streamflow_cal[val_start:val_end] - ts[val_start:val_end, "discharge_mm_d"])

cat("\nVALIDATION PERIOD (1996-2010):\n")
cat("  KGE  =", round(KGE_val, 3), "\n")
cat("  NSE  =", round(NSE_val, 3), "\n")
cat("  RMSE =", round(RMSE_val, 3), "mm/day\n")
cat("  BIAS =", round(BIAS_val, 3), "mm/day\n")

# ============================================================================
# 10. VISUALIZATION - TIME SERIES
# ============================================================================
cat("\n\nGenerating visualizations...\n")

# Full period overview (subset for clarity)
DAYS <- 720
start_day <- 11000  # Change to plot different periods

png("HBV_Performance_Timeline.png", width = 1200, height = 800, res = 100)
par(mar = c(2, 4, 0.5, 0.5), mfrow = c(3, 1))

# Precipitation
plot(x = ts[start_day:(start_day+DAYS), "date"],
     y = ts[start_day:(start_day+DAYS), "precipitation_mm"],  
     type = "l", xaxt = "n", xlab = "",
     col = "royalblue", ylim = c(max(ts[, "precipitation_mm"]), 0), 
     ylab = "P (mm/day)", main = "HBV Model Performance")

# Simulated vs Observed
plot(x = ts[start_day:(start_day+DAYS), "date"],
     y = streamflow_cal[start_day:(start_day+DAYS)],
     type = "l", col = "dodgerblue", xlab = "Date",
     ylab = "Q (mm/day)", lwd = 1.5)
lines(x = ts[start_day:(start_day+DAYS), "date"],
      y = ts[start_day:(start_day+DAYS), "discharge_mm_d"], 
      col = "tomato", lwd = 1.5)
legend("topleft", legend = c("Observed", "Simulated"), 
       col = c("tomato", "dodgerblue"), lty = 1, cex = 0.9)

# Residuals
residuals <- streamflow_cal[start_day:(start_day+DAYS)] - ts[start_day:(start_day+DAYS), "discharge_mm_d"]
plot(x = ts[start_day:(start_day+DAYS), "date"],
     y = residuals,
     type = "l", col = "gray60", xlab = "Date",
     ylab = "Residuals (mm/day)")
abline(h = 0, col = "red", lty = 2)

dev.off()
cat("Saved: HBV_Performance_Timeline.png\n")

# ============================================================================
# 11. PARAMETRIC UNCERTAINTY ANALYSIS (BEHAVIORAL PARAMETER SETS)
# ============================================================================
cat("\n\n=== PARAMETRIC UNCERTAINTY ANALYSIS ===\n")

# Define best parameter sets (top 1% of performance)
cutoff <- (calNSE$value * -1) - (calNSE$value * -1 * 0.01)
best_perform <- which((calNSE$POP.FIT.ALL * -1) > cutoff, arr.ind = TRUE)

cat("Number of behavioral parameter sets (top 1%):", nrow(best_perform), "\n")

# Extract best parameter sets
best_sets <- data.frame(matrix(NA, nrow = nrow(best_perform), ncol = 12))
colnames(best_sets) <- param_names

for (i in 1:nrow(best_perform)) { 
  best_sets[i, ] <- as.numeric(calNSE$POP.ALL[best_perform[i, 2], 1:12, best_perform[i, 1]])
}

# Standardize parameters for comparison
standard_params <- (best_sets - mins[col(best_sets)]) / ranges[col(best_sets)]

# Visualize parameter uncertainty
png("HBV_Parameter_Uncertainty.png", width = 1200, height = 400, res = 100)
boxplot(standard_params, names = param_names, ylab = "Parameter range (normalized)",
        main = "Behavioral Parameter Sets - HBV Model", ylim = c(0, 1))
dev.off()
cat("Saved: HBV_Parameter_Uncertainty.png\n")

# ============================================================================
# 12. SAVE CALIBRATION RESULTS
# ============================================================================
cat("\n\nSaving results...\n")

# Save calibrated model
save(calNSE, file = "HBV_Calibration_Results.RData")
save(streamflow_cal, file = "HBV_Simulated_Streamflow.RData")

# Save summary to CSV
summary_table <- data.frame(
  Metric = c("KGE_Cal", "NSE_Cal", "RMSE_Cal", "BIAS_Cal", 
             "KGE_Val", "NSE_Val", "RMSE_Val", "BIAS_Val"),
  Value = c(KGE_cal, NSE_cal, RMSE_cal, BIAS_cal,
            KGE_val, NSE_val, RMSE_val, BIAS_val)
)
write.csv(summary_table, "HBV_Performance_Metrics.csv", row.names = FALSE)
write.csv(data.frame(Parameter = param_names, Calibrated = x_cal), "HBV_Calibrated_Parameters.csv", row.names = FALSE)

cat("Saved:\n")
cat("  - HBV_Calibration_Results.RData\n")
cat("  - HBV_Simulated_Streamflow.RData\n")
cat("  - HBV_Performance_Metrics.csv\n")
cat("  - HBV_Calibrated_Parameters.csv\n")

cat("\n\n=== HBV CALIBRATION COMPLETED ===\n")
