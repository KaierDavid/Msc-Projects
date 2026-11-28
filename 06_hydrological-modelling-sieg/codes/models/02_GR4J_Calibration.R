###################################################################################################
####            GR4J Model Calibration using Shuffled Complex Evolution SCE algorithm      ###########
####                          Following Teacher's Approach                                 ###########
###################################################################################################

# Clear workspace
rm(list = ls())

# Required libraries
library(airGR)
library(hydroGOF)
library(SoilHyP)  # for the SCE-UA optimization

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
# Convert to POSIXct for airGR compatibility
DatesR <- as.POSIXct(ts$date)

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
# 3. PREPARE GR4J MODEL - CREATE INPUTS OBJECT
# ============================================================================
cat("\nPreparing GR4J model inputs...\n")

InputsModel <- CreateInputsModel(
  FUN_MOD = RunModel_GR4J,
  DatesR = DatesR,
  Precip = ts$precipitation_mm,
  PotEvap = ts$pet_mm
)

cat("InputsModel created successfully\n")

# ============================================================================
# 4. SETUP WARM-UP AND RUN PERIODS
# ============================================================================
cat("\nSetting up warm-up and calibration periods...\n")

# Indices for warm-up period
Ind_WarmUp <- seq(warmup_start, warmup_end)

# Indices for calibration period (calibration happens after warm-up)
Ind_Run <- seq(cal_start, cal_end)

cat("Warm-up period length:", length(Ind_WarmUp), "days\n")
cat("Calibration period length:", length(Ind_Run), "days\n")

# Create RunOptions object
RunOptions <- CreateRunOptions(
  FUN_MOD = RunModel_GR4J,
  InputsModel = InputsModel,
  IndPeriod_Run = Ind_Run,
  IndPeriod_WarmUp = Ind_WarmUp
)

# ============================================================================
# 5. GR4J PARAMETERS SETUP
# ============================================================================
cat("\n\n=== GR4J PARAMETER INFORMATION ===\n")
cat("GR4J has 4 parameters:\n")
cat("  X1: Production store capacity [mm] (range: 1-1500)\n")
cat("  X2: Intercatchment exchange coefficient [mm/day] (range: -10-5)\n")
cat("  X3: Routing store capacity [mm] (range: 1-500)\n")
cat("  X4: Unit hydrograph time constant [day] (range: 0.5-4)\n")

# Initial parameters (reasonable starting values)
Param_init <- c(X1 = 300, X2 = 0, X3 = 100, X4 = 1)

# Parameter bounds
Param_lower <- c(X1 = 1, X2 = -10, X3 = 1, X4 = 0.5)
Param_upper <- c(X1 = 1500, X2 = 5, X3 = 500, X4 = 4)

cat("\nInitial parameter values:\n")
print(Param_init)

# ============================================================================
# 6. TEST INITIAL MODEL PERFORMANCE
# ============================================================================
cat("\n\nTesting initial model with default parameters...\n")

OutputsModel_init <- RunModel(
  InputsModel = InputsModel,
  RunOptions = RunOptions,
  Param = Param_init,
  FUN_MOD = RunModel_GR4J
)

# Extract simulated discharge and convert to mm/day for comparison
# airGR outputs discharge in mm/day on the calibration period
cal_length <- length(Ind_Run)

KGE_init <- KGE(
  sim = OutputsModel_init$Qsim[1:cal_length],
  obs = ts[cal_start:cal_end, "discharge_mm_d"]
)
NSE_init <- NSE(
  sim = OutputsModel_init$Qsim[1:cal_length],
  obs = ts[cal_start:cal_end, "discharge_mm_d"]
)

cat("Initial model performance (calibration period):\n")
cat("  KGE =", round(KGE_init, 3), "\n")
cat("  NSE =", round(NSE_init, 3), "\n")

# ============================================================================
# 7. OBJECTIVE FUNCTION FOR OPTIMIZATION
# ============================================================================
cat("\n\nDefining objective function (NSE)...\n")

OBJ <- function(par) {
  
  # Run model with candidate parameters
  OutputsModel <- RunModel(
    InputsModel = InputsModel,
    RunOptions = RunOptions,
    Param = par,
    FUN_MOD = RunModel_GR4J
  )
  
  # Calculate NSE on calibration period
  cal_length <- length(Ind_Run)
  
  NSE_value <- NSE(
    sim = OutputsModel$Qsim[1:cal_length],
    obs = ts[cal_start:cal_end, "discharge_mm_d"]
  )
  
  # Handle NA values
  if (is.na(NSE_value)) {
    return(-1)
  }
  
  return(NSE_value)
}

# ============================================================================
# 8. AUTOMATED CALIBRATION WITH SCE-UA
# ============================================================================
cat("\n\n=== STARTING AUTOMATED CALIBRATION ===\n")
cat("Algorithm: Shuffled Complex Evolution (SCE-UA)\n")
cat("Model: GR4J\n")
cat("Objective Function: NSE (to be maximized)\n")
cat("Number of parameters: 4\n")

calibration_start_time <- Sys.time()

calNSE <- SCEoptim(
  FUN = OBJ,
  par = Param_init,
  lower = Param_lower,
  upper = Param_upper,
  control = list(
    ncomplex = 8,           # Number of complexes (for 4 parameters)
    initsample = "random",  # Random initial sampling
    trace = 1,              # Print progress
    fnscale = -1,           # Maximize (not minimize)
    returnpop = TRUE        # Save all evaluated parameter sets
  )
)

calibration_time <- difftime(Sys.time(), calibration_start_time, units = "mins")
cat("\n\nCalibration completed in", round(calibration_time, 2), "minutes\n")

# ============================================================================
# 9. EXTRACT AND DISPLAY CALIBRATED PARAMETERS
# ============================================================================
cat("\n\n=== CALIBRATION RESULTS ===\n")

Param_cal <- calNSE$par

cat("\nOptimized GR4J parameters:\n")
print(data.frame(
  Parameter = names(Param_cal),
  Initial = Param_init,
  Calibrated = Param_cal,
  Change_percent = ((Param_cal - Param_init) / Param_init * 100)
))

# ============================================================================
# 10. MODEL VALIDATION
# ============================================================================
cat("\n\n=== MODEL VALIDATION ===\n")

# Run model with calibrated parameters
OutputsModel_cal <- RunModel(
  InputsModel = InputsModel,
  RunOptions = RunOptions,
  Param = Param_cal,
  FUN_MOD = RunModel_GR4J
)

# Calibration period performance
cal_length <- length(Ind_Run)
KGE_cal <- KGE(
  sim = OutputsModel_cal$Qsim[1:cal_length],
  obs = ts[cal_start:cal_end, "discharge_mm_d"]
)
NSE_cal <- NSE(
  sim = OutputsModel_cal$Qsim[1:cal_length],
  obs = ts[cal_start:cal_end, "discharge_mm_d"]
)
RMSE_cal <- sqrt(mean((OutputsModel_cal$Qsim[1:cal_length] - ts[cal_start:cal_end, "discharge_mm_d"])^2))
BIAS_cal <- mean(OutputsModel_cal$Qsim[1:cal_length] - ts[cal_start:cal_end, "discharge_mm_d"])

cat("CALIBRATION PERIOD (1976-1995):\n")
cat("  KGE  =", round(KGE_cal, 3), "\n")
cat("  NSE  =", round(NSE_cal, 3), "\n")
cat("  RMSE =", round(RMSE_cal, 3), "mm/day\n")
cat("  BIAS =", round(BIAS_cal, 3), "mm/day\n")

# For validation period, we need to run the model for the validation period
# Re-create RunOptions for validation period
RunOptions_val <- CreateRunOptions(
  FUN_MOD = RunModel_GR4J,
  InputsModel = InputsModel,
  IndPeriod_Run = seq(val_start, val_end),
  IndPeriod_WarmUp = Ind_WarmUp
)

OutputsModel_val <- RunModel(
  InputsModel = InputsModel,
  RunOptions = RunOptions_val,
  Param = Param_cal,
  FUN_MOD = RunModel_GR4J
)

val_length <- length(seq(val_start, val_end))
KGE_val <- KGE(
  sim = OutputsModel_val$Qsim[1:val_length],
  obs = ts[val_start:val_end, "discharge_mm_d"]
)
NSE_val <- NSE(
  sim = OutputsModel_val$Qsim[1:val_length],
  obs = ts[val_start:val_end, "discharge_mm_d"]
)
RMSE_val <- sqrt(mean((OutputsModel_val$Qsim[1:val_length] - ts[val_start:val_end, "discharge_mm_d"])^2))
BIAS_val <- mean(OutputsModel_val$Qsim[1:val_length] - ts[val_start:val_end, "discharge_mm_d"])

cat("\nVALIDATION PERIOD (1996-2010):\n")
cat("  KGE  =", round(KGE_val, 3), "\n")
cat("  NSE  =", round(NSE_val, 3), "\n")
cat("  RMSE =", round(RMSE_val, 3), "mm/day\n")
cat("  BIAS =", round(BIAS_val, 3), "mm/day\n")

# ============================================================================
# 11. VISUALIZATION - TIME SERIES
# ============================================================================
cat("\n\nGenerating visualizations...\n")

# Create full-period simulation for visualization
RunOptions_full <- CreateRunOptions(
  FUN_MOD = RunModel_GR4J,
  InputsModel = InputsModel,
  IndPeriod_Run = seq(cal_start, val_end),
  IndPeriod_WarmUp = Ind_WarmUp
)

OutputsModel_full <- RunModel(
  InputsModel = InputsModel,
  RunOptions = RunOptions_full,
  Param = Param_cal,
  FUN_MOD = RunModel_GR4J
)

# Combine simulations for full period visualization
streamflow_full <- rep(NA, nrow(ts))
streamflow_full[cal_start:val_end] <- OutputsModel_full$Qsim

# Time series plot
DAYS <- 720
start_day <- 11000

png("GR4J_Performance_Timeline.png", width = 1200, height = 800, res = 100)
par(mar = c(2, 4, 0.5, 0.5), mfrow = c(3, 1))

# Precipitation
plot(x = ts[start_day:(start_day+DAYS), "date"],
     y = ts[start_day:(start_day+DAYS), "precipitation_mm"],  
     type = "l", xaxt = "n", xlab = "",
     col = "royalblue", ylim = c(max(ts[, "precipitation_mm"]), 0), 
     ylab = "P (mm/day)", main = "GR4J Model Performance")

# Simulated vs Observed
plot(x = ts[start_day:(start_day+DAYS), "date"],
     y = streamflow_full[start_day:(start_day+DAYS)],
     type = "l", col = "dodgerblue", xlab = "Date",
     ylab = "Q (mm/day)", lwd = 1.5)
lines(x = ts[start_day:(start_day+DAYS), "date"],
      y = ts[start_day:(start_day+DAYS), "discharge_mm_d"], 
      col = "tomato", lwd = 1.5)
legend("topleft", legend = c("Observed", "Simulated"), 
       col = c("tomato", "dodgerblue"), lty = 1, cex = 0.9)

# Residuals
residuals <- streamflow_full[start_day:(start_day+DAYS)] - ts[start_day:(start_day+DAYS), "discharge_mm_d"]
plot(x = ts[start_day:(start_day+DAYS), "date"],
     y = residuals,
     type = "l", col = "gray60", xlab = "Date",
     ylab = "Residuals (mm/day)")
abline(h = 0, col = "red", lty = 2)

dev.off()
cat("Saved: GR4J_Performance_Timeline.png\n")

# ============================================================================
# 12. PARAMETRIC UNCERTAINTY ANALYSIS
# ============================================================================
cat("\n\n=== PARAMETRIC UNCERTAINTY ANALYSIS ===\n")

# Define best parameter sets (top 1% of performance)
cutoff <- (calNSE$value * -1) - (calNSE$value * -1 * 0.01)
best_perform <- which((calNSE$POP.FIT.ALL * -1) > cutoff, arr.ind = TRUE)

cat("Number of behavioral parameter sets (top 1%):", nrow(best_perform), "\n")

# Extract best parameter sets
best_sets <- data.frame(matrix(NA, nrow = nrow(best_perform), ncol = 4))
colnames(best_sets) <- names(Param_cal)

for (i in 1:nrow(best_perform)) { 
  best_sets[i, ] <- as.numeric(calNSE$POP.ALL[best_perform[i, 2], 1:4, best_perform[i, 1]])
}

# Standardize parameters for comparison
param_ranges <- Param_upper - Param_lower
standard_params <- (best_sets - Param_lower[col(best_sets)]) / param_ranges[col(best_sets)]

# Visualize parameter uncertainty
png("GR4J_Parameter_Uncertainty.png", width = 800, height = 400, res = 100)
boxplot(standard_params, names = names(Param_cal), 
        ylab = "Parameter range (normalized)",
        main = "Behavioral Parameter Sets - GR4J Model", ylim = c(0, 1))
dev.off()
cat("Saved: GR4J_Parameter_Uncertainty.png\n")

# ============================================================================
# 13. SAVE CALIBRATION RESULTS
# ============================================================================
cat("\n\nSaving results...\n")

# Save calibrated model
save(calNSE, file = "GR4J_Calibration_Results.RData")
save(streamflow_full, file = "GR4J_Simulated_Streamflow.RData")

# Save summary to CSV
summary_table <- data.frame(
  Metric = c("KGE_Cal", "NSE_Cal", "RMSE_Cal", "BIAS_Cal", 
             "KGE_Val", "NSE_Val", "RMSE_Val", "BIAS_Val"),
  Value = c(KGE_cal, NSE_cal, RMSE_cal, BIAS_cal,
            KGE_val, NSE_val, RMSE_val, BIAS_val)
)
write.csv(summary_table, "GR4J_Performance_Metrics.csv", row.names = FALSE)
write.csv(data.frame(Parameter = names(Param_cal), Calibrated = Param_cal), 
          "GR4J_Calibrated_Parameters.csv", row.names = FALSE)

cat("Saved:\n")
cat("  - GR4J_Calibration_Results.RData\n")
cat("  - GR4J_Simulated_Streamflow.RData\n")
cat("  - GR4J_Performance_Metrics.csv\n")
cat("  - GR4J_Calibrated_Parameters.csv\n")

cat("\n\n=== GR4J CALIBRATION COMPLETED ===\n")
