###################################################################################################
####                  HBV vs GR4J Model Comparison and Evaluation                       ###########
####                          Following Teacher's Approach                               ###########
###################################################################################################

# Clear workspace
rm(list = ls())

# Required libraries
library(hydroGOF)
library(ggplot2)
library(gridExtra)

# ============================================================================
# USER INPUT
# ============================================================================
# setwd("~/Studium/Master/04_Semester/Hydrological Modelling/hydrological-modelling/")  # run scripts from the project folder instead
CATCHMENT_AREA_KM2 <- 2827.09

# ============================================================================
# 1. LOAD DATA AND RESULTS
# ============================================================================
cat("Loading data and calibration results...\n")

ts <- read.csv('your_data.csv')
ts$date <- as.Date(ts$date, format = "%Y-%m-%d")
ts$discharge_mm_d <- (ts$discharge_m3_s * 86.4) / CATCHMENT_AREA_KM2

# Load HBV results
load("HBV_Calibration_Results.RData")
load("HBV_Simulated_Streamflow.RData")
calNSE_HBV <- calNSE
streamflow_HBV <- streamflow_cal
rm(calNSE, streamflow_cal)

# Load GR4J results
load("GR4J_Calibration_Results.RData")
load("GR4J_Simulated_Streamflow.RData")
calNSE_GR4J <- calNSE
streamflow_GR4J <- streamflow_full
rm(calNSE, streamflow_full)

# Load CSV files
HBV_params <- read.csv("HBV_Calibrated_Parameters.csv")
GR4J_params <- read.csv("GR4J_Calibrated_Parameters.csv")
HBV_metrics <- read.csv("HBV_Performance_Metrics.csv")
GR4J_metrics <- read.csv("GR4J_Performance_Metrics.csv")

# ============================================================================
# 2. PERIOD DEFINITIONS
# ============================================================================
warmup_start <- which(ts$date == as.Date("1965-01-01"))
warmup_end <- which(ts$date == as.Date("1975-12-31"))
cal_start <- which(ts$date == as.Date("1976-01-01"))
cal_end <- which(ts$date == as.Date("1995-12-31"))
val_start <- which(ts$date == as.Date("1996-01-01"))
val_end <- which(ts$date == as.Date("2010-12-31"))

# ============================================================================
# 3. PERFORMANCE COMPARISON TABLE
# ============================================================================
cat("\n\n========================================\n")
cat("MODEL PERFORMANCE COMPARISON\n")
cat("========================================\n\n")

# Create comprehensive comparison
comparison <- data.frame(
  Model = c("HBV", "HBV", "GR4J", "GR4J"),
  Period = c("Calibration (1976-1995)", "Validation (1996-2010)", 
             "Calibration (1976-1995)", "Validation (1996-2010)"),
  KGE = c(HBV_metrics$Value[1], HBV_metrics$Value[5],
          GR4J_metrics$Value[1], GR4J_metrics$Value[5]),
  NSE = c(HBV_metrics$Value[2], HBV_metrics$Value[6],
          GR4J_metrics$Value[2], GR4J_metrics$Value[6]),
  RMSE = c(HBV_metrics$Value[3], HBV_metrics$Value[7],
           GR4J_metrics$Value[3], GR4J_metrics$Value[7]),
  BIAS = c(HBV_metrics$Value[4], HBV_metrics$Value[8],
           GR4J_metrics$Value[4], GR4J_metrics$Value[8])
)

print(comparison)

cat("\n\nSummary:\n")
cat("--------\n")
cat("Calibration Period NSE:\n")
cat("  HBV:  ", round(HBV_metrics$Value[2], 3), "\n")
cat("  GR4J: ", round(GR4J_metrics$Value[2], 3), "\n")
cat("  Difference (HBV - GR4J): ", round(HBV_metrics$Value[2] - GR4J_metrics$Value[2], 3), "\n\n")

cat("Validation Period NSE:\n")
cat("  HBV:  ", round(HBV_metrics$Value[6], 3), "\n")
cat("  GR4J: ", round(GR4J_metrics$Value[6], 3), "\n")
cat("  Difference (HBV - GR4J): ", round(HBV_metrics$Value[6] - GR4J_metrics$Value[6], 3), "\n\n")

# Determine best model based on validation NSE
best_model <- ifelse(HBV_metrics$Value[6] > GR4J_metrics$Value[6], "HBV", "GR4J")
cat("Best model (validation NSE): ", best_model, "\n")

# ============================================================================
# 4. PARAMETER COMPARISON
# ============================================================================
cat("\n\n========================================\n")
cat("PARAMETER COMPARISON\n")
cat("========================================\n\n")

cat("HBV Calibrated Parameters:\n")
print(HBV_params)

cat("\n\nGR4J Calibrated Parameters:\n")
print(GR4J_params)

# ============================================================================
# 5. OPTIMIZATION CONVERGENCE ANALYSIS
# ============================================================================
cat("\n\n========================================\n")
cat("OPTIMIZATION CONVERGENCE\n")
cat("========================================\n\n")

# Extract best fitness from each iteration
best_fitness_HBV <- -1 * calNSE_HBV$POP.FIT.ALL[, 1]
best_fitness_GR4J <- -1 * calNSE_GR4J$POP.FIT.ALL[, 1]

cat("HBV Optimization:\n")
cat("  Initial best NSE:  ", round(best_fitness_HBV[1], 3), "\n")
cat("  Final best NSE:    ", round(best_fitness_HBV[length(best_fitness_HBV)], 3), "\n")
cat("  Number of iterations: ", length(best_fitness_HBV), "\n")

cat("\nGR4J Optimization:\n")
cat("  Initial best NSE:  ", round(best_fitness_GR4J[1], 3), "\n")
cat("  Final best NSE:    ", round(best_fitness_GR4J[length(best_fitness_GR4J)], 3), "\n")
cat("  Number of iterations: ", length(best_fitness_GR4J), "\n")

# ============================================================================
# 6. VISUALIZATION 1: CONVERGENCE PLOTS
# ============================================================================
cat("\nGenerating convergence plots...\n")

png("Model_Comparison_Convergence.png", width = 1200, height = 600, res = 100)
par(mar = c(4, 4, 1, 0.5), mfrow = c(1, 2))

# HBV convergence
plot(-1 * calNSE_HBV$POP.FIT.ALL[, 1], 
     ylab = "Best NSE", xlab = "Iteration",
     type = "l", col = "dodgerblue", lwd = 2,
     main = "HBV Model Convergence")
grid()

# GR4J convergence
plot(-1 * calNSE_GR4J$POP.FIT.ALL[, 1], 
     ylab = "Best NSE", xlab = "Iteration",
     type = "l", col = "tomato", lwd = 2,
     main = "GR4J Model Convergence")
grid()

dev.off()
cat("Saved: Model_Comparison_Convergence.png\n")

# ============================================================================
# 7. VISUALIZATION 2: PERFORMANCE METRICS COMPARISON
# ============================================================================
cat("Generating performance metrics comparison...\n")

png("Model_Comparison_Metrics.png", width = 1400, height = 900, res = 100)
par(mar = c(4, 4, 1, 0.5), mfrow = c(2, 3))

# KGE comparison
metrics_data <- data.frame(
  Period = c("Cal", "Val"),
  HBV = c(HBV_metrics$Value[1], HBV_metrics$Value[5]),
  GR4J = c(GR4J_metrics$Value[1], GR4J_metrics$Value[5])
)
barplot(t(metrics_data[, 2:3]), beside = TRUE, names.arg = metrics_data$Period,
        main = "KGE Comparison", ylab = "KGE", col = c("dodgerblue", "tomato"),
        legend.text = c("HBV", "GR4J"), ylim = c(0, 1))

# NSE comparison
metrics_data <- data.frame(
  Period = c("Cal", "Val"),
  HBV = c(HBV_metrics$Value[2], HBV_metrics$Value[6]),
  GR4J = c(GR4J_metrics$Value[2], GR4J_metrics$Value[6])
)
barplot(t(metrics_data[, 2:3]), beside = TRUE, names.arg = metrics_data$Period,
        main = "NSE Comparison", ylab = "NSE", col = c("dodgerblue", "tomato"),
        legend.text = c("HBV", "GR4J"), ylim = c(0, 1))

# RMSE comparison
metrics_data <- data.frame(
  Period = c("Cal", "Val"),
  HBV = c(HBV_metrics$Value[3], HBV_metrics$Value[7]),
  GR4J = c(GR4J_metrics$Value[3], GR4J_metrics$Value[7])
)
barplot(t(metrics_data[, 2:3]), beside = TRUE, names.arg = metrics_data$Period,
        main = "RMSE Comparison", ylab = "RMSE (mm/day)", col = c("dodgerblue", "tomato"),
        legend.text = c("HBV", "GR4J"))

# BIAS comparison
metrics_data <- data.frame(
  Period = c("Cal", "Val"),
  HBV = c(HBV_metrics$Value[4], HBV_metrics$Value[8]),
  GR4J = c(GR4J_metrics$Value[4], GR4J_metrics$Value[8])
)
barplot(t(metrics_data[, 2:3]), beside = TRUE, names.arg = metrics_data$Period,
        main = "BIAS Comparison", ylab = "BIAS (mm/day)", col = c("dodgerblue", "tomato"),
        legend.text = c("HBV", "GR4J"))

# Model stability (NSE_cal - NSE_val)
stability <- data.frame(
  Model = c("HBV", "GR4J"),
  Degradation = c(HBV_metrics$Value[2] - HBV_metrics$Value[6],
                  GR4J_metrics$Value[2] - GR4J_metrics$Value[6])
)
barplot(stability$Degradation, names.arg = stability$Model,
        main = "Model Stability\n(Lower is Better)", ylab = "NSE Degradation",
        col = c("dodgerblue", "tomato"), ylim = c(0, max(stability$Degradation) * 1.2))

# Performance scatter
plot(c(HBV_metrics$Value[2], GR4J_metrics$Value[2]),
     c(HBV_metrics$Value[6], GR4J_metrics$Value[6]),
     xlim = c(0, 1), ylim = c(0, 1),
     xlab = "Calibration NSE", ylab = "Validation NSE",
     main = "Calibration vs Validation\nPerformance",
     pch = 16, cex = 3, col = c("dodgerblue", "tomato"))
abline(0, 1, lty = 2, col = "gray50")
legend("topleft", legend = c("HBV", "GR4J"), col = c("dodgerblue", "tomato"), pch = 16)
text(c(HBV_metrics$Value[2], GR4J_metrics$Value[2]),
     c(HBV_metrics$Value[6], GR4J_metrics$Value[6]),
     labels = c("HBV", "GR4J"), pos = 3)

dev.off()
cat("Saved: Model_Comparison_Metrics.png\n")

# ============================================================================
# 8. VISUALIZATION 3: TIME SERIES COMPARISON
# ============================================================================
cat("Generating time series comparison plots...\n")

# Select time window for detailed comparison
DAYS <- 730
start_day <- 11000

# Prepare data for the selected period
period_indices <- start_day:(start_day + DAYS)
obs_data <- ts[period_indices, "discharge_mm_d"]
dates <- ts[period_indices, "date"]
sim_HBV <- streamflow_HBV[period_indices]
sim_GR4J <- streamflow_GR4J[period_indices]

png("Model_Comparison_TimeSeries.png", width = 1200, height = 600, res = 100)
par(mar = c(3, 4, 1, 0.5), mfrow = c(1, 1))

plot(dates, obs_data, type = "l", col = "black", lwd = 2,
     xlab = "Date", ylab = "Streamflow (mm/day)",
     main = "HBV vs GR4J Model Simulations",
     ylim = c(0, max(obs_data, sim_HBV, sim_GR4J, na.rm = TRUE) * 1.05))

lines(dates, sim_HBV, type = "l", col = "dodgerblue", lwd = 1.5, lty = 2)
lines(dates, sim_GR4J, type = "l", col = "tomato", lwd = 1.5, lty = 2)

legend("topright", legend = c("Observed", "HBV", "GR4J"),
       col = c("black", "dodgerblue", "tomato"), lwd = c(2, 1.5, 1.5),
       lty = c(1, 2, 2), cex = 0.9)

dev.off()
cat("Saved: Model_Comparison_TimeSeries.png\n")

# ============================================================================
# 9. RESIDUAL ANALYSIS
# ============================================================================
cat("\nPerforming residual analysis...\n")

residuals_HBV <- streamflow_HBV[val_start:val_end] - ts[val_start:val_end, "discharge_mm_d"]
residuals_GR4J <- streamflow_GR4J[val_start:val_end] - ts[val_start:val_end, "discharge_mm_d"]

# Calculate residual statistics
residual_stats <- data.frame(
  Model = c("HBV", "GR4J"),
  Mean_Residual = c(mean(residuals_HBV, na.rm = TRUE), mean(residuals_GR4J, na.rm = TRUE)),
  Std_Residual = c(sd(residuals_HBV, na.rm = TRUE), sd(residuals_GR4J, na.rm = TRUE)),
  Max_Absolute = c(max(abs(residuals_HBV), na.rm = TRUE), max(abs(residuals_GR4J), na.rm = TRUE))
)

cat("\nResidual Statistics (Validation Period):\n")
print(residual_stats)

# Plot residuals
png("Model_Comparison_Residuals.png", width = 1200, height = 600, res = 100)
par(mar = c(3, 4, 1, 0.5), mfrow = c(1, 2))

# HBV residuals
hist(residuals_HBV, breaks = 50, col = "dodgerblue", alpha = 0.7,
     main = "HBV Residuals (Validation)", xlab = "Residuals (mm/day)", ylab = "Frequency")
abline(v = 0, col = "red", lty = 2, lwd = 2)
abline(v = mean(residuals_HBV, na.rm = TRUE), col = "darkblue", lty = 2, lwd = 2)

# GR4J residuals
hist(residuals_GR4J, breaks = 50, col = "tomato", alpha = 0.7,
     main = "GR4J Residuals (Validation)", xlab = "Residuals (mm/day)", ylab = "Frequency")
abline(v = 0, col = "red", lty = 2, lwd = 2)
abline(v = mean(residuals_GR4J, na.rm = TRUE), col = "darkred", lty = 2, lwd = 2)

dev.off()
cat("Saved: Model_Comparison_Residuals.png\n")

# ============================================================================
# 10. SAVE COMPARISON SUMMARY
# ============================================================================
cat("\n\nSaving comparison summary...\n")

write.csv(comparison, "Model_Comparison_Performance.csv", row.names = FALSE)
write.csv(residual_stats, "Model_Comparison_Residuals.csv", row.names = FALSE)

# Create comprehensive summary text file
summary_text <- paste("
========================================
HBV vs GR4J MODEL COMPARISON SUMMARY
========================================

CATCHMENT AREA: ", CATCHMENT_AREA_KM2, " km²

BEST MODEL (based on validation NSE): ", best_model, "

========================================
CALIBRATION PERIOD (1976-1995)
========================================
HBV:
  - KGE: ", round(HBV_metrics$Value[1], 3), "
  - NSE: ", round(HBV_metrics$Value[2], 3), "
  - RMSE: ", round(HBV_metrics$Value[3], 3), " mm/day
  - BIAS: ", round(HBV_metrics$Value[4], 3), " mm/day

GR4J:
  - KGE: ", round(GR4J_metrics$Value[1], 3), "
  - NSE: ", round(GR4J_metrics$Value[2], 3), "
  - RMSE: ", round(GR4J_metrics$Value[3], 3), " mm/day
  - BIAS: ", round(GR4J_metrics$Value[4], 3), " mm/day

========================================
VALIDATION PERIOD (1996-2010)
========================================
HBV:
  - KGE: ", round(HBV_metrics$Value[5], 3), "
  - NSE: ", round(HBV_metrics$Value[6], 3), "
  - RMSE: ", round(HBV_metrics$Value[7], 3), " mm/day
  - BIAS: ", round(HBV_metrics$Value[8], 3), " mm/day

GR4J:
  - KGE: ", round(GR4J_metrics$Value[5], 3), "
  - NSE: ", round(GR4J_metrics$Value[6], 3), "
  - RMSE: ", round(GR4J_metrics$Value[7], 3), " mm/day
  - BIAS: ", round(GR4J_metrics$Value[8], 3), " mm/day

========================================
MODEL STABILITY
========================================
HBV NSE degradation (Cal-Val): ", round(HBV_metrics$Value[2] - HBV_metrics$Value[6], 3), "
GR4J NSE degradation (Cal-Val): ", round(GR4J_metrics$Value[2] - GR4J_metrics$Value[6], 3), "
(Lower is better)

========================================
RESIDUAL ANALYSIS (Validation Period)
========================================
", paste(apply(residual_stats, 1, function(x) {
  paste("\n", x[1], ":\n",
        "  Mean Residual: ", round(as.numeric(x[2]), 4), "\n",
        "  Std Residual: ", round(as.numeric(x[3]), 4), "\n",
        "  Max Absolute: ", round(as.numeric(x[4]), 4))
}), collapse = ""), "

========================================
INTERPRETATION
========================================
NSE interpretation:
  - Perfect: 1.0
  - Good: > 0.75
  - Fair: 0.5-0.75
  - Poor: < 0.5

KGE interpretation:
  - Perfect: 1.0
  - Good: > 0.75
  - Fair: 0.5-0.75
  - Poor: < 0.5

")

writeLines(summary_text, "Model_Comparison_Summary.txt")
cat("Saved: Model_Comparison_Summary.txt\n")

cat("\n\n========================================\n")
cat("COMPARISON ANALYSIS COMPLETED\n")
cat("========================================\n")
cat("\nGenerated files:\n")
cat("  1. Model_Comparison_Performance.csv\n")
cat("  2. Model_Comparison_Residuals.csv\n")
cat("  3. Model_Comparison_Summary.txt\n")
cat("  4. Model_Comparison_Convergence.png\n")
cat("  5. Model_Comparison_Metrics.png\n")
cat("  6. Model_Comparison_TimeSeries.png\n")
cat("  7. Model_Comparison_Residuals.png\n")
