# ============================================================
# LUCAS SPAIN — SOC PREDICTION FROM VNIR
# Baseline (leak-free, reproducible) with ALL STRATEGIES
# FIXED VERSION - Proper parallel processing and error handling
# ============================================================

# -------------------------
# 0) LIBRARIES
# -------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(pls)
  library(prospectr)
  library(doParallel)
  library(caret)
  library(randomForest)
  library(e1071)
  library(tidyr)
})

# -------------------------
# 1) SETTINGS
# -------------------------
SEED <- 42
set.seed(SEED)
OUTDIR <- "test_spain"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# Register parallel backend for pls (but careful with caret)
n_cores <- max(1, parallel::detectCores() - 1)
cl <- makeCluster(n_cores)
registerDoParallel(cl)

# For caret, we'll use a separate approach - either sequential or with proper cluster
# We'll use sequential for caret to avoid .doSnowGlobals error
caret_parallel <- FALSE  # Set to FALSE to avoid parallel issues with caret

# -------------------------
# 2) LOAD DATA
# -------------------------
# Set your working directory or use full paths
# setwd("~/Studium/Master/03_Semester/imaging&nonimaging/assignment")  # run scripts from the project folder instead
lab <- read.csv("data/Spain/Spain_lab.csv")
spc <- read.csv("data/Spain/Spain_spc.csv")

# Quick structure check
str(lab)
str(spc)

# -------------------------
# 3) CLEAN + MERGE
# -------------------------
# Check duplicates
cat("Duplicates in lab:", sum(duplicated(lab$SAMPLE_ID)), "\n")
cat("Duplicates in spc:", sum(duplicated(spc$X)), "\n")

# Remove duplicates (keep first occurrence)
lab <- lab[!duplicated(lab$SAMPLE_ID), ]
spc <- spc[!duplicated(spc$X), ]

# Merge: lab ID = SAMPLE_ID, spc ID = X
data_all <- merge(lab, spc, by.x = "SAMPLE_ID", by.y = "X")

# Basic filtering
data_all <- data_all %>%
  filter(!is.na(SOC)) %>%
  filter(SOC <= 200)  # Remove extreme outliers if any

# Identify spectral columns (X500 ... X2499 etc.)
spec_cols <- names(data_all)[grepl("^X\\d+$", names(data_all))]
wavs <- as.numeric(sub("^X", "", spec_cols))

# -------------------------
# 3.1) CHECK SPECTRAL RANGE
# -------------------------
spec_check <- tibble(
  n_bands = length(wavs),
  min_nm  = min(wavs),
  max_nm  = max(wavs),
  step_min = min(diff(sort(wavs))),
  step_max = max(diff(sort(wavs)))
)
print(spec_check)
write.csv(spec_check, file.path(OUTDIR, "spectral_range_check.csv"), row.names = FALSE)

# Create X matrix (only spectra)
X_full <- as.matrix(data_all[, spec_cols])
y_full <- data_all$SOC

# -------------------------
# 4) DATA SPLIT 70/30
#    Kennard–Stone on spectra ONLY (leak-free)
# -------------------------
ks <- kenStone(
  X_full,
  k = floor(0.70 * nrow(X_full)),
  metric = "euclid"
)

calib <- data_all[ks$model, ]
test  <- data_all[ks$test, ]

X_cal <- as.matrix(calib[, spec_cols])
y_cal <- calib$SOC

X_te  <- as.matrix(test[,  spec_cols])
y_te  <- test$SOC

# Save fixed split indices for full reproducibility
split_idx <- list(
  SEED = SEED,
  calib_rows = ks$model,
  test_rows  = ks$test
)
saveRDS(split_idx, file.path(OUTDIR, "fixed_split_indices.rds"))

# -------------------------
# 5) REPRESENTATIVENESS (SOC) — TABLE + PLOTS
# -------------------------
summary_tbl <- bind_rows(
  tibble(Set = "Full",  SOC = data_all$SOC),
  tibble(Set = "Calib", SOC = calib$SOC),
  tibble(Set = "Test",  SOC = test$SOC)
) %>%
  group_by(Set) %>%
  summarise(
    N = n(),
    Mean = mean(SOC),
    SD = sd(SOC),
    Median = median(SOC),
    Q05 = quantile(SOC, 0.05),
    Q95 = quantile(SOC, 0.95),
    Min = min(SOC),
    Max = max(SOC),
    .groups = "drop"
  )

print(summary_tbl)
write.csv(summary_tbl, file.path(OUTDIR, "representativeness_soc_summary.csv"), row.names = FALSE)

# Create histograms
p_hist <- bind_rows(
  tibble(Set="Full",  SOC=data_all$SOC),
  tibble(Set="Calib", SOC=calib$SOC),
  tibble(Set="Test",  SOC=test$SOC)
) %>%
  ggplot(aes(x = SOC)) +
  geom_histogram(bins = 30, fill = "steelblue", color = "black") +
  facet_wrap(~Set, ncol = 1, scales = "free_y") +
  theme_minimal() +
  labs(title = "SOC distribution: Full vs Calibration vs Test",
       x = "SOC", y = "Count")
ggsave(file.path(OUTDIR, "soc_histograms.png"), p_hist, width = 7, height = 7, dpi = 200)

# Create density plot
p_dens <- bind_rows(
  tibble(Set="Full",  SOC=data_all$SOC),
  tibble(Set="Calib", SOC=calib$SOC),
  tibble(Set="Test",  SOC=test$SOC)
) %>%
  ggplot(aes(x = SOC, color = Set)) +
  geom_density(linewidth = 1) +
  theme_minimal() +
  labs(title = "SOC density comparison", x = "SOC", y = "Density")
ggsave(file.path(OUTDIR, "soc_density.png"), p_dens, width = 7, height = 4.5, dpi = 200)

# Create boxplot
p_box <- bind_rows(
  tibble(Set="Full",  SOC=data_all$SOC),
  tibble(Set="Calib", SOC=calib$SOC),
  tibble(Set="Test",  SOC=test$SOC)
) %>%
  ggplot(aes(x = Set, y = SOC, fill = Set)) +
  geom_boxplot() +
  theme_minimal() +
  labs(title = "SOC boxplots: Full vs Calibration vs Test", x = "", y = "SOC") +
  theme(legend.position = "none")
ggsave(file.path(OUTDIR, "soc_boxplots.png"), p_box, width = 7, height = 4.5, dpi = 200)

# -------------------------
# 6) HELPERS: METRICS + PLOT
# -------------------------
metrics_reg <- function(obs, pred) {
  # Remove NAs for calculation
  valid <- !is.na(obs) & !is.na(pred)
  obs <- obs[valid]
  pred <- pred[valid]
  
  if(length(obs) == 0) return(tibble(R2 = NA, RMSE = NA, Bias = NA, RPD = NA))
  
  rmse <- sqrt(mean((pred - obs)^2, na.rm = TRUE))
  bias <- mean(pred - obs, na.rm = TRUE)
  r2 <- 1 - sum((obs - pred)^2, na.rm = TRUE) / sum((obs - mean(obs, na.rm = TRUE))^2, na.rm = TRUE)
  rpd <- sd(obs, na.rm = TRUE) / rmse
  tibble(R2 = r2, RMSE = rmse, Bias = bias, RPD = rpd)
}

plot_obs_pred <- function(obs, pred, title) {
  # Remove NA values for plotting
  valid <- !is.na(obs) & !is.na(pred)
  obs <- obs[valid]
  pred <- pred[valid]
  
  if(length(obs) == 0) {
    plot(1, type = "n", main = "No valid predictions")
    return()
  }
  
  ggplot(tibble(Observed=obs, Predicted=pred), aes(Observed, Predicted)) +
    geom_point(alpha=0.6) +
    geom_abline(intercept=0, slope=1, linetype="dashed", color = "red") +
    theme_minimal() +
    labs(title=title, x="Observed SOC", y="Predicted SOC") +
    coord_fixed()
}

# -------------------------
# 7) FIXED CV SEGMENTS (pls-compatible)
# -------------------------
K <- 10
set.seed(SEED)
cv_seg <- cvsegments(nrow(X_cal), k = K, type = "random")

# -------------------------
# 8) PLSR RUNNER (CV->best ncomp, then predict TEST)
# -------------------------
run_plsr <- function(Xtr, ytr, Xte, yte, cv_seg, spec_names,
                     max_comp = 30, center = TRUE, scale = FALSE) {
  
  # Input validation
  if(nrow(Xtr) < 5) {
    cat("Warning: Too few calibration samples\n")
    return(list(
      model = NULL,
      opt_ncomp = NA,
      pred = rep(NA, nrow(Xte)),
      metrics = metrics_reg(yte, rep(NA, length(yte))),
      rmsep_cv = rep(NA, max_comp+1)
    ))
  }
  
  Xtr <- as.matrix(Xtr)
  Xte <- as.matrix(Xte)
  
  # Build data frames with correct names
  calib_df <- data.frame(SOC = ytr, Xtr, check.names = FALSE)
  test_df  <- data.frame(SOC = yte, Xte, check.names = FALSE)
  
  # Ensure column names are valid
  colnames(calib_df) <- c("SOC", make.names(spec_names, unique = TRUE))
  colnames(test_df)  <- c("SOC", make.names(spec_names, unique = TRUE))
  
  # Safe limit for ncomp
  max_comp <- min(max_comp, ncol(Xtr) - 1, nrow(Xtr) - 2)  # Leave at least 2 df
  max_comp <- max(1, max_comp)
  
  # Fit PLSR model
  fit <- tryCatch({
    plsr(
      SOC ~ .,
      data = calib_df,
      ncomp = max_comp,
      validation = "CV",
      segments = cv_seg,
      center = center,
      scale = scale
    )
  }, error = function(e) {
    cat("PLSR fitting error:", e$message, "\n")
    return(NULL)
  })
  
  if(is.null(fit)) {
    return(list(
      model = NULL,
      opt_ncomp = NA,
      pred = rep(NA, nrow(Xte)),
      metrics = metrics_reg(yte, rep(NA, length(yte))),
      rmsep_cv = rep(NA, max_comp+1)
    ))
  }
  
  rmsep_cv <- as.numeric(RMSEP(fit)$val["CV", "SOC", ])
  # rmsep_cv includes comp 0 at index 1; ignore it for selection
  opt_ncomp <- which.min(rmsep_cv[-1])
  
  pred <- tryCatch({
    as.numeric(predict(fit, newdata = test_df, ncomp = opt_ncomp))
  }, error = function(e) {
    cat("Prediction error:", e$message, "\n")
    rep(NA, nrow(Xte))
  })
  
  list(
    model = fit,
    opt_ncomp = opt_ncomp,
    pred = pred,
    metrics = metrics_reg(yte, pred),
    rmsep_cv = rmsep_cv
  )
}

# -------------------------
# 9) BASELINE MODEL: RAW PLSR (NO SPECTRAL PREPROCESSING)
# -------------------------
cat("\n================ BASELINE: RAW PLSR ================\n")

baseline <- run_plsr(
  Xtr = X_cal, ytr = y_cal,
  Xte = X_te,  yte = y_te,
  cv_seg = cv_seg,
  spec_names = spec_cols,
  max_comp = 30,
  center = TRUE,
  scale = FALSE
)

baseline_tbl <- baseline$metrics %>%
  mutate(strategy = "Baseline", 
         variant = "PLSR_raw", 
         ncomp = baseline$opt_ncomp,
         preprocessing = "none")

print(baseline_tbl)
write.csv(baseline_tbl, file.path(OUTDIR, "baseline_metrics.csv"), row.names = FALSE)

p_base <- plot_obs_pred(
  y_te, baseline$pred,
  paste0("Baseline PLSR raw (ncomp=", baseline$opt_ncomp, ")")
)
ggsave(file.path(OUTDIR, "baseline_obs_pred.png"), p_base, width = 6.5, height = 5, dpi = 200)

# Save CV RMSEP curve
rmsep_tbl <- tibble(
  ncomp = 0:(length(baseline$rmsep_cv)-1),
  RMSEP_CV = baseline$rmsep_cv
)
write.csv(rmsep_tbl, file.path(OUTDIR, "baseline_rmsep_cv.csv"), row.names = FALSE)

# ============================================================
# STRATEGY 1: SELECTIVE ENSEMBLE PREPROCESSING (SEP)
# Based on Bian et al. (2020)
# ============================================================

cat("\n================ STRATEGY 1: SEP ================\n")

# ------------------------------------------------------------
# 1) PREPROCESSING REPOSITORY
# ------------------------------------------------------------
prep_steps <- list(
  
  # Savitzky-Golay 1st derivative
  sg1 = list(
    fit = function(X) list(),
    transform = function(X, obj) {
      prospectr::savitzkyGolay(X, m = 1, p = 2, w = 11)
    }
  ),
  
  # Savitzky-Golay 2nd derivative
  sg2 = list(
    fit = function(X) list(),
    transform = function(X, obj) {
      prospectr::savitzkyGolay(X, m = 2, p = 2, w = 11)
    }
  ),
  
  # Savitzky-Golay smoothing only (0 derivative)
  sg0 = list(
    fit = function(X) list(),
    transform = function(X, obj) {
      prospectr::savitzkyGolay(X, m = 0, p = 2, w = 11)
    }
  ),
  
  # Standard Normal Variate
  snv = list(
    fit = function(X) list(),
    transform = function(X, obj) {
      prospectr::standardNormalVariate(X)
    }
  ),
  
  # Multiplicative Scatter Correction
  msc = list(
    fit = function(X) list(),
    transform = function(X, obj) {
      prospectr::msc(X)
    }
  ),
  
  # Mean centering
  mc = list(
    fit = function(X) {
      list(center = colMeans(X, na.rm = TRUE))
    },
    transform = function(X, obj) {
      scale(X, center = obj$center, scale = FALSE)
    }
  ),
  
  # Auto-scaling (mean centering + unit variance)
  as = list(
    fit = function(X) {
      list(center = colMeans(X, na.rm = TRUE),
           scale = apply(X, 2, sd, na.rm = TRUE))
    },
    transform = function(X, obj) {
      scale(X, center = obj$center, scale = obj$scale)
    }
  )
)

# ------------------------------------------------------------
# 2) PIPELINE UTILITIES
# ------------------------------------------------------------
fit_pipeline <- function(X, pipeline_names) {
  objs <- list()
  X_tmp <- X
  
  for (p in pipeline_names) {
    if (p %in% names(prep_steps)) {
      objs[[p]] <- prep_steps[[p]]$fit(X_tmp)
      X_tmp <- prep_steps[[p]]$transform(X_tmp, objs[[p]])
    }
  }
  objs
}

apply_pipeline <- function(X, pipe_objs, pipeline_names) {
  X_tmp <- X
  
  for (p in pipeline_names) {
    if (p %in% names(prep_steps)) {
      X_tmp <- prep_steps[[p]]$transform(X_tmp, pipe_objs[[p]])
    }
  }
  X_tmp
}

# ------------------------------------------------------------
# 3) FACTORIAL GRID
# ------------------------------------------------------------
# Define preprocessing families
factorial_factors <- list(
  derivative = c("none", "sg1", "sg2"),    # First or second derivative
  scatter    = c("none", "snv", "msc"),    # Scatter correction
  smooth     = c("none", "sg0"),           # Smoothing only
  scaling    = c("none", "mc", "as")       # Centering/scaling
)

# Create all combinations
sep_grid <- expand.grid(factorial_factors, stringsAsFactors = FALSE)
sep_grid <- sep_grid[!duplicated(sep_grid), ]  # Remove duplicates

# Limit number of combinations if too many (for speed)
if(nrow(sep_grid) > 100) {
  set.seed(SEED)
  sep_grid <- sep_grid[sample(1:nrow(sep_grid), 100), ]
}

cat("Total combinations to test:", nrow(sep_grid), "\n")

# ------------------------------------------------------------
# 4) RUN SEP SEARCH
# ------------------------------------------------------------
all_submodel_preds  <- list()
all_submodel_rmsecv <- numeric(nrow(sep_grid))
all_submodel_metrics <- list()

cat("\nRunning SEP combinations...\n")

for (i in 1:nrow(sep_grid)) {
  
  # Get active preprocessing steps (remove "none")
  pipeline_vec <- as.character(sep_grid[i, ])
  active_pipe  <- pipeline_vec[pipeline_vec != "none"]
  
  # Apply preprocessing pipeline
  if(length(active_pipe) == 0) {
    Xtr_p <- X_cal
    Xte_p <- X_te
    current_spec_names <- spec_cols
  } else {
    # Fit pipeline on calibration data only (LEAK-FREE!)
    pipe_obj <- fit_pipeline(X_cal, active_pipe)
    Xtr_p <- apply_pipeline(X_cal, pipe_obj, active_pipe)
    Xte_p <- apply_pipeline(X_te,  pipe_obj, active_pipe)
    
    # Handle wavelength trimming from Savitzky-Golay
    current_spec_names <- spec_cols
    if (ncol(Xtr_p) != length(spec_cols)) {
      # SG filters trim edges - adjust wavelength names
      trim <- (length(spec_cols) - ncol(Xtr_p)) / 2
      if (trim > 0 && trim == floor(trim)) {
        current_spec_names <- spec_cols[(trim+1):(length(spec_cols)-trim)]
      } else {
        current_spec_names <- spec_cols[1:ncol(Xtr_p)]
      }
    }
  }
  
  # Run PLSR with CV
  res <- tryCatch({
    run_plsr(
      Xtr_p, y_cal,
      Xte_p, y_te,
      cv_seg,
      current_spec_names,
      max_comp = 30
    )
  }, error = function(e) {
    cat("Error in combination", i, ":", e$message, "\n")
    return(NULL)
  })
  
  if (!is.null(res) && !is.na(res$metrics$RMSE)) {
    all_submodel_rmsecv[i] <- min(res$rmsep_cv[-1], na.rm = TRUE)
    all_submodel_preds[[i]] <- res$pred
    all_submodel_metrics[[i]] <- res$metrics
  } else {
    all_submodel_rmsecv[i] <- NA
    all_submodel_preds[[i]] <- NA
    all_submodel_metrics[[i]] <- NULL
  }
  
  if(i %% 10 == 0) cat("Completed:", i, "/", nrow(sep_grid), "\n")
}

# ------------------------------------------------------------
# 5) IDENTIFY BEST PREPROCESSING
# ------------------------------------------------------------
# Remove NA results
valid_idx <- which(!is.na(all_submodel_rmsecv) & is.finite(all_submodel_rmsecv))

if(length(valid_idx) > 0) {
  best_idx <- valid_idx[which.min(all_submodel_rmsecv[valid_idx])]
  
  best_pipeline_vec <- as.character(sep_grid[best_idx, ])
  best_active_pipe  <- best_pipeline_vec[best_pipeline_vec != "none"]
  
  cat("\nBest preprocessing combination:\n")
  print(sep_grid[best_idx, ])
  cat("Active pipeline steps:", paste(best_active_pipe, collapse=" -> "), "\n")
  cat("Minimum CV RMSE:", round(all_submodel_rmsecv[best_idx], 4), "\n")
  
  # Create summary table of SEP runs
  s1_tbl <- sep_grid[valid_idx, ] %>%
    mutate(
      RMSE_CV = all_submodel_rmsecv[valid_idx],
      strategy = "SEP",
      variant = apply(sep_grid[valid_idx, ], 1, function(x) paste(x, collapse="_"))
    ) %>%
    arrange(RMSE_CV)
  
  print(head(s1_tbl, 10))
  write.csv(s1_tbl, file.path(OUTDIR, "strategy1_sep_results.csv"), row.names = FALSE)
  
  # Apply best preprocessing to calibration and test data
  if(length(best_active_pipe) == 0) {
    X_cal_best <- X_cal
    X_te_best  <- X_te
    spec_names_best <- spec_cols
  } else {
    best_obj <- fit_pipeline(X_cal, best_active_pipe)
    X_cal_best <- apply_pipeline(X_cal, best_obj, best_active_pipe)
    X_te_best  <- apply_pipeline(X_te,  best_obj, best_active_pipe)
    
    # Adjust wavelength names
    if (ncol(X_cal_best) != length(spec_cols)) {
      trim <- (length(spec_cols) - ncol(X_cal_best)) / 2
      if (trim > 0 && trim == floor(trim)) {
        spec_names_best <- spec_cols[(trim+1):(length(spec_cols)-trim)]
      } else {
        spec_names_best <- spec_cols[1:ncol(X_cal_best)]
      }
    } else {
      spec_names_best <- spec_cols
    }
  }
  
  # Ensure matrices
  X_cal_best <- as.matrix(X_cal_best)
  X_te_best <- as.matrix(X_te_best)
  
  # Run final model with best preprocessing
  best_sep_model <- run_plsr(
    Xtr = X_cal_best, ytr = y_cal,
    Xte = X_te_best,  yte = y_te,
    cv_seg = cv_seg,
    spec_names = spec_names_best,
    max_comp = 30
  )
  
  best_sep_metrics <- best_sep_model$metrics %>%
    mutate(
      strategy = "Strategy1_SEP",
      variant = paste("SEP", paste(best_active_pipe, collapse="_"), sep="_"),
      ncomp = best_sep_model$opt_ncomp,
      preprocessing = paste(best_active_pipe, collapse=" + ")
    )
  
  print(best_sep_metrics)
  
  # Plot best SEP result
  p_sep <- plot_obs_pred(
    y_te, best_sep_model$pred,
    paste0("Strategy 1: SEP (", paste(best_active_pipe, collapse=" + "), 
           ", ncomp=", best_sep_model$opt_ncomp, ")")
  )
  ggsave(file.path(OUTDIR, "strategy1_sep_obs_pred.png"), p_sep, width = 6.5, height = 5, dpi = 200)
  
} else {
  cat("\nWARNING: No valid SEP combinations found. Using raw spectra for subsequent strategies.\n")
  X_cal_best <- X_cal
  X_te_best <- X_te
  spec_names_best <- spec_cols
  best_active_pipe <- character(0)
  
  best_sep_metrics <- baseline_tbl %>%
    mutate(
      strategy = "Strategy1_SEP",
      variant = "SEP_none",
      preprocessing = "none"
    )
}

# ============================================================
# STRATEGY 2: MACHINE LEARNING WITH BEST PREPROCESSING
# ============================================================

cat("\n================ STRATEGY 2: RF & SVR with BEST PREPROCESSING ================\n")

# ------------------------------------------------------------
# 1) Prepare data with best preprocessing from Strategy 1
# ------------------------------------------------------------
cal_df <- data.frame(SOC = y_cal, X_cal_best)
colnames(cal_df)[-1] <- make.names(spec_names_best, unique = TRUE)

te_df <- data.frame(SOC = y_te, X_te_best)
colnames(te_df)[-1] <- make.names(spec_names_best, unique = TRUE)

# ------------------------------------------------------------
# 2) Cross-validation setup - SEQUENTIAL to avoid parallel issues
# ------------------------------------------------------------
ctrl <- trainControl(
  method = "cv",
  number = 5,
  savePredictions = FALSE,
  allowParallel = FALSE  # Important: set to FALSE to avoid .doSnowGlobals error
)

# ------------------------------------------------------------
# 3) RANDOM FOREST
# ------------------------------------------------------------
cat("\nTraining Random Forest (sequential)...\n")

set.seed(SEED)
rf_fit <- tryCatch({
  train(
    SOC ~ .,
    data = cal_df,
    method = "rf",
    trControl = ctrl,
    tuneLength = 5,
    ntree = 500,
    importance = TRUE,
    na.action = na.omit
  )
}, error = function(e) {
  cat("RF error:", e$message, "\n")
  # Try with simpler settings if error
  tryCatch({
    train(
      SOC ~ .,
      data = cal_df,
      method = "rf",
      trControl = trainControl(method = "cv", number = 3, allowParallel = FALSE),
      tuneLength = 3,
      ntree = 300,
      na.action = na.omit
    )
  }, error = function(e2) {
    cat("RF fallback also failed:", e2$message, "\n")
    return(NULL)
  })
})

if (!is.null(rf_fit)) {
  rf_pred <- predict(rf_fit, newdata = te_df)
  
  rf_met <- metrics_reg(y_te, rf_pred) %>%
    mutate(
      strategy = "Strategy2_ML",
      variant  = paste0("RandomForest_", paste(best_active_pipe, collapse="_")),
      ncomp    = NA,
      preprocessing = paste(best_active_pipe, collapse=" + ")
    )
  
  print(rf_met)
  
  # Plot RF results
  p_rf <- plot_obs_pred(y_te, rf_pred, 
                        paste0("Strategy 2: Random Forest (", 
                               paste(best_active_pipe, collapse=" + "), ")"))
  if(!is.null(p_rf)) ggsave(file.path(OUTDIR, "strategy2_rf_obs_pred.png"), p_rf, width = 6.5, height = 5, dpi = 200)
} else {
  rf_met <- NULL
  cat("Random Forest modeling failed\n")
}

# ------------------------------------------------------------
# 4) SUPPORT VECTOR REGRESSION
# ------------------------------------------------------------
cat("\nTraining Support Vector Regression (sequential)...\n")

set.seed(SEED)
svr_fit <- tryCatch({
  train(
    SOC ~ .,
    data = cal_df,
    method = "svmRadial",
    trControl = ctrl,
    tuneLength = 5,
    preProcess = c("center", "scale"),  # Additional scaling for SVM
    na.action = na.omit
  )
}, error = function(e) {
  cat("SVR error:", e$message, "\n")
  # Try with simpler settings
  tryCatch({
    train(
      SOC ~ .,
      data = cal_df,
      method = "svmRadial",
      trControl = trainControl(method = "cv", number = 3, allowParallel = FALSE),
      tuneLength = 3,
      preProcess = c("center", "scale"),
      na.action = na.omit
    )
  }, error = function(e2) {
    cat("SVR fallback also failed:", e2$message, "\n")
    return(NULL)
  })
})

if (!is.null(svr_fit)) {
  svr_pred <- predict(svr_fit, newdata = te_df)
  
  svr_met <- metrics_reg(y_te, svr_pred) %>%
    mutate(
      strategy = "Strategy2_ML",
      variant  = paste0("SVR_", paste(best_active_pipe, collapse="_")),
      ncomp    = NA,
      preprocessing = paste(best_active_pipe, collapse=" + ")
    )
  
  print(svr_met)
  
  # Plot SVR results
  p_svr <- plot_obs_pred(y_te, svr_pred, 
                         paste0("Strategy 2: SVR (", 
                                paste(best_active_pipe, collapse=" + "), ")"))
  if(!is.null(p_svr)) ggsave(file.path(OUTDIR, "strategy2_svr_obs_pred.png"), p_svr, width = 6.5, height = 5, dpi = 200)
} else {
  svr_met <- NULL
  cat("SVR modeling failed\n")
}

# Combine ML results
s2_tbl <- bind_rows(
  if(!is.null(rf_met)) rf_met else NULL,
  if(!is.null(svr_met)) svr_met else NULL
) %>%
  arrange(RMSE)

if(nrow(s2_tbl) > 0) {
  write.csv(s2_tbl, file.path(OUTDIR, "strategy2_ml_results.csv"), row.names = FALSE)
  print(s2_tbl)
}

# ============================================================
# STRATEGY 3: LAND-COVER STRATIFIED PLSR
# ============================================================

cat("\n================ STRATEGY 3: LC1-STRATIFIED PLSR ================\n")

# ------------------------------------------------------------
# 1) Create broad LC1 class (first digit)
# ------------------------------------------------------------
calib$LC1_broad <- substr(as.character(calib$LC1), 1, 1)
test$LC1_broad  <- substr(as.character(test$LC1), 1, 1)

cat("\nLC1 class distribution in calibration:\n")
print(table(calib$LC1_broad))
cat("\nLC1 class distribution in test:\n")
print(table(test$LC1_broad))

classes <- sort(unique(calib$LC1_broad))

# ------------------------------------------------------------
# 2) GLOBAL MODEL (reference for fallback)
# ------------------------------------------------------------
# Use best preprocessing from Strategy 1
global_model <- run_plsr(
  Xtr = X_cal_best,
  ytr = y_cal,
  Xte = X_te_best,
  yte = y_te,
  cv_seg = cv_seg,
  spec_names = spec_names_best,
  max_comp = 30
)

cat("\nGlobal model (best preprocessing) ncomp:", global_model$opt_ncomp, "\n")
print(global_model$metrics)

# ------------------------------------------------------------
# 3) Train class-specific models
# ------------------------------------------------------------
model_list <- list()
opt_ncomp_list <- list()
pred_strat <- rep(NA, nrow(test))

for (cl in classes) {
  
  cat("\nProcessing class:", cl, "\n")
  
  # Get indices for this class
  idx_cal_cl <- which(calib$LC1_broad == cl)
  idx_te_cl  <- which(test$LC1_broad == cl)
  
  if(length(idx_te_cl) == 0) {
    cat("  No test samples for this class\n")
    next
  }
  
  X_cal_cl <- X_cal_best[idx_cal_cl, , drop = FALSE]
  y_cal_cl <- y_cal[idx_cal_cl]
  X_te_cl  <- X_te_best[idx_te_cl, , drop = FALSE]
  y_te_cl  <- y_te[idx_te_cl]
  
  # Require minimum samples for stable model
  if (length(idx_cal_cl) < 10) {
    cat("  Too few calibration samples (", length(idx_cal_cl), 
        ") - will use GLOBAL fallback\n")
    model_list[[cl]] <- NULL
    next
  }
  
  # Create class-specific CV segments
  set.seed(SEED)
  if (length(idx_cal_cl) >= 15) {
    cv_seg_cl <- cvsegments(length(idx_cal_cl), k = min(5, floor(length(idx_cal_cl)/3)))
  } else {
    cv_seg_cl <- cvsegments(length(idx_cal_cl), k = 3)
  }
  
  # Train class-specific model
  res_cl <- tryCatch({
    run_plsr(
      Xtr = X_cal_cl,
      ytr = y_cal_cl,
      Xte = X_te_cl,
      yte = y_te_cl,
      cv_seg = cv_seg_cl,
      spec_names = spec_names_best,
      max_comp = min(15, length(idx_cal_cl) - 2)
    )
  }, error = function(e) {
    cat("  Error in class", cl, ":", e$message, "\n")
    return(NULL)
  })
  
  if (!is.null(res_cl) && !is.na(res_cl$metrics$RMSE)) {
    model_list[[cl]] <- res_cl$model
    opt_ncomp_list[[cl]] <- res_cl$opt_ncomp
    
    if (length(idx_te_cl) > 0) {
      pred_strat[idx_te_cl] <- res_cl$pred
      cat("  Test samples:", length(idx_te_cl), 
          "| Optimal ncomp:", res_cl$opt_ncomp,
          "| RMSE:", round(res_cl$metrics$RMSE, 3), "\n")
    }
  } else {
    model_list[[cl]] <- NULL
  }
}

# ------------------------------------------------------------
# 4) Fallback for missing predictions (use GLOBAL model)
# ------------------------------------------------------------
missing_idx <- which(is.na(pred_strat))
if (length(missing_idx) > 0) {
  cat("\nApplying GLOBAL fallback for", length(missing_idx), "missing predictions\n")
  
  # Get test data for missing indices
  X_te_missing <- X_te_best[missing_idx, , drop = FALSE]
  
  # Predict with global model
  if(!is.null(global_model$model)) {
    global_pred <- tryCatch({
      as.numeric(predict(
        global_model$model,
        newdata = data.frame(SOC = y_te[missing_idx], X_te_missing),
        ncomp = global_model$opt_ncomp
      ))
    }, error = function(e) {
      cat("Global prediction error:", e$message, "\n")
      return(rep(NA, length(missing_idx)))
    })
    
    # Assign global predictions to missing indices
    pred_strat[missing_idx] <- global_pred
  } else {
    cat("Global model is NULL, cannot make fallback predictions\n")
  }
}

# Final check for any remaining NAs
if(any(is.na(pred_strat))) {
  cat("Warning: Still have", sum(is.na(pred_strat)), "NA predictions\n")
  # Fill remaining NAs with mean of calibration SOC as last resort
  pred_strat[is.na(pred_strat)] <- mean(y_cal, na.rm = TRUE)
}

# ------------------------------------------------------------
# 5) Evaluate Strategy 3
# ------------------------------------------------------------
s3_metrics <- metrics_reg(y_te, pred_strat) %>%
  mutate(
    strategy = "Strategy3_Stratified",
    variant  = paste0("PLSR_LC1_stratified_", paste(best_active_pipe, collapse="_")),
    ncomp    = NA,
    preprocessing = paste(best_active_pipe, collapse=" + ")
  )

print(s3_metrics)

# Class-specific metrics
class_stats_s3 <- test %>%
  mutate(
    LC1_broad = substr(as.character(LC1), 1, 1),
    Observed  = y_te,
    Predicted = pred_strat
  ) %>%
  group_by(LC1_broad) %>%
  summarise(
    N    = n(),
    R2   = 1 - sum((Observed - Predicted)^2, na.rm = TRUE) /
      sum((Observed - mean(Observed, na.rm = TRUE))^2, na.rm = TRUE),
    RMSE = sqrt(mean((Observed - Predicted)^2, na.rm = TRUE)),
    Bias = mean(Predicted - Observed, na.rm = TRUE),
    RPD  = sd(Observed, na.rm = TRUE) / 
      sqrt(mean((Observed - Predicted)^2, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  arrange(RMSE)

print(class_stats_s3)

# Save results
write.csv(class_stats_s3, file.path(OUTDIR, "strategy3_class_metrics.csv"), row.names = FALSE)
write.csv(s3_metrics, file.path(OUTDIR, "strategy3_metrics.csv"), row.names = FALSE)

# Plot Strategy 3 results
p_s3 <- plot_obs_pred(y_te, pred_strat,
                      paste0("Strategy 3: LC1-Stratified PLSR (",
                             paste(best_active_pipe, collapse=" + "), ")"))
if(!is.null(p_s3)) {
  ggsave(file.path(OUTDIR, "strategy3_obs_pred.png"), p_s3, width = 6.5, height = 5, dpi = 200)
}

# ============================================================
# FINAL MODEL COMPARISON
# ============================================================

cat("\n================ FINAL MODEL COMPARISON ================\n")

# Collect all results
comparison_tbl <- bind_rows(
  baseline_tbl,
  best_sep_metrics,
  if(exists("rf_met") && !is.null(rf_met)) rf_met else NULL,
  if(exists("svr_met") && !is.null(svr_met)) svr_met else NULL,
  s3_metrics
) %>%
  arrange(RMSE)

print(comparison_tbl)

# Add rank
comparison_tbl <- comparison_tbl %>%
  mutate(Rank = row_number())

write.csv(comparison_tbl, file.path(OUTDIR, "all_models_comparison.csv"), row.names = FALSE)

# Create comparison bar plot
p_comp <- comparison_tbl %>%
  ggplot(aes(x = reorder(variant, RMSE), y = RMSE, fill = strategy)) +
  geom_col() +
  coord_flip() +
  theme_minimal() +
  labs(title = "Model Comparison by RMSE",
       x = "", y = "RMSE") +
  theme(legend.position = "bottom")

ggsave(file.path(OUTDIR, "model_comparison.png"), p_comp, width = 10, height = 6, dpi = 200)

# Create summary text file
sink(file.path(OUTDIR, "analysis_summary.txt"))
cat("========================================\n")
cat("SOIL SPECTROSCOPY ANALYSIS SUMMARY\n")
cat("========================================\n\n")
cat("Date:", date(), "\n")
cat("Seed:", SEED, "\n")
cat("Total samples:", nrow(data_all), "\n")
cat("Calibration samples:", nrow(calib), "\n")
cat("Test samples:", nrow(test), "\n\n")

cat("SPECTRAL RANGE:\n")
print(spec_check)
cat("\n")

if(exists("best_active_pipe") && length(best_active_pipe) > 0) {
  cat("BEST PREPROCESSING (from Strategy 1):\n")
  cat("Pipeline:", paste(best_active_pipe, collapse=" -> "), "\n")
  if(exists("all_submodel_rmsecv") && length(valid_idx) > 0) {
    cat("CV RMSE:", round(all_submodel_rmsecv[best_idx], 4), "\n\n")
  }
}

cat("TOP 3 MODELS:\n")
print(head(comparison_tbl, 3))
cat("\n")

cat("ALL MODELS:\n")
print(comparison_tbl)
cat("\n")

cat("========================================\n")
cat("END OF SUMMARY\n")
cat("========================================\n")
sink()

# Print final message
cat("\n========================================\n")
cat("ANALYSIS COMPLETE!\n")
cat("Results saved in:", OUTDIR, "\n")
cat("========================================\n")

# Clean up parallel cluster
stopCluster(cl)
registerDoSEQ()