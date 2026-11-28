# ============================================================
# LUCAS SPAIN — SOC PREDICTION FROM VNIR
# Baseline (leak-free, reproducible)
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
})

# -------------------------
# 1) SETTINGS
# -------------------------
SEED <- 42
set.seed(SEED)

OUTDIR <- "outputs_spain"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# Optional parallel backend (pls itself is not heavily parallel, but ok for later steps)
n_cores <- max(1, parallel::detectCores() - 1)
cl <- makeCluster(n_cores)
registerDoParallel(cl)

# -------------------------
# 2) LOAD DATA
# -------------------------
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
sum(duplicated(lab$SAMPLE_ID))
sum(duplicated(spc$X))

# Remove duplicates (keep first occurrence)
lab <- lab[!duplicated(lab$SAMPLE_ID), ]
spc <- spc[!duplicated(spc$X), ]

# Merge: lab ID = SAMPLE_ID, spc ID = X
data_all <- merge(lab, spc, by.x = "SAMPLE_ID", by.y = "X")

# Basic filtering (document this in report)
data_all <- data_all %>%
  filter(!is.na(SOC)) %>%
  filter(SOC <= 200)

# Identify spectral columns (X500 ... X2499 etc.)
spec_cols <- names(data_all)[grepl("^X\\d+$", names(data_all))]
wavs <- as.numeric(sub("^X", "", spec_cols))

# -------------------------
# 3.1) CHECK SPECTRAL RANGE (500–2499 nm, 2 nm)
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

# Optional strict check (uncomment if you want script to stop when range mismatch)
# stopifnot(min(wavs) == 500, max(wavs) == 2499, all(diff(sort(wavs)) == 2))

# Create X matrix (only spectra)
X_full <- as.matrix(data_all[, spec_cols])
y_full <- data_all$SOC

# -------------------------
# 4) DATA SPLIT 70/30
#    Kennard–Stone on spectra ONLY (leak-free)
# -------------------------
# IMPORTANT: Do NOT include SOC in the selection space (no target leakage)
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

p_hist <- bind_rows(
  tibble(Set="Full",  SOC=data_all$SOC),
  tibble(Set="Calib", SOC=calib$SOC),
  tibble(Set="Test",  SOC=test$SOC)
) %>%
  ggplot(aes(x = SOC)) +
  geom_histogram(bins = 30) +
  facet_wrap(~Set, ncol = 1, scales = "free_y") +
  theme_minimal() +
  labs(title = "SOC distribution: Full vs Calibration vs Test",
       x = "SOC", y = "Count")

ggsave(file.path(OUTDIR, "soc_histograms.png"), p_hist, width = 7, height = 7, dpi = 200)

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

p_box <- bind_rows(
  tibble(Set="Full",  SOC=data_all$SOC),
  tibble(Set="Calib", SOC=calib$SOC),
  tibble(Set="Test",  SOC=test$SOC)
) %>%
  ggplot(aes(x = Set, y = SOC)) +
  geom_boxplot() +
  theme_minimal() +
  labs(title = "SOC boxplots: Full vs Calibration vs Test", x = "", y = "SOC")

ggsave(file.path(OUTDIR, "soc_boxplots.png"), p_box, width = 7, height = 4.5, dpi = 200)

# -------------------------
# 6) HELPERS: METRICS + PLOT
# -------------------------
metrics_reg <- function(obs, pred) {
  obs <- as.numeric(obs); pred <- as.numeric(pred)
  rmse <- sqrt(mean((pred - obs)^2))
  bias <- mean(pred - obs)
  r2 <- 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)
  rpd <- sd(obs) / rmse
  tibble(R2 = r2, RMSE = rmse, Bias = bias, RPD = rpd)
}

plot_obs_pred <- function(obs, pred, title) {
  ggplot(tibble(Observed=obs, Predicted=pred), aes(Observed, Predicted)) +
    geom_point(alpha=0.6) +
    geom_abline(intercept=0, slope=1, linetype="dashed") +
    theme_minimal() +
    labs(title=title, x="Observed SOC", y="Predicted SOC")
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
  
  Xtr <- as.matrix(Xtr)
  Xte <- as.matrix(Xte)
  
  # Build data frames with correct names
  calib_df <- data.frame(SOC = ytr, Xtr, check.names = FALSE)
  test_df  <- data.frame(SOC = yte, Xte, check.names = FALSE)
  
  names(calib_df) <- c("SOC", spec_names)
  names(test_df)  <- c("SOC", spec_names)
  
  # Safe limit for ncomp
  max_comp <- min(max_comp, ncol(Xtr) - 1)
  max_comp <- max(1, max_comp)
  
  fit <- plsr(
    SOC ~ .,
    data = calib_df,
    ncomp = max_comp,
    validation = "CV",
    segments = cv_seg,
    center = center,
    scale = scale
  )
  
  rmsep_cv <- as.numeric(RMSEP(fit)$val["CV", "SOC", ])
  # rmsep_cv includes comp 0 at index 1; ignore it for selection
  opt_ncomp <- which.min(rmsep_cv[-1])
  
  pred <- as.numeric(predict(fit, newdata = test_df, ncomp = opt_ncomp))
  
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
  mutate(strategy = "Baseline", variant = "PLSR_raw", ncomp = baseline$opt_ncomp)

print(baseline_tbl)
write.csv(baseline_tbl, file.path(OUTDIR, "baseline_metrics.csv"), row.names = FALSE)

p_base <- plot_obs_pred(
  y_te, baseline$pred,
  paste0("Baseline PLSR raw (ncomp=", baseline$opt_ncomp, ")")
)
ggsave(file.path(OUTDIR, "baseline_obs_pred.png"), p_base, width = 6.5, height = 5, dpi = 200)

# Optional: save CV RMSEP curve values
rmsep_tbl <- tibble(
  ncomp = 0:(length(baseline$rmsep_cv)-1),
  RMSEP_CV = baseline$rmsep_cv
)
write.csv(rmsep_tbl, file.path(OUTDIR, "baseline_rmsep_cv.csv"), row.names = FALSE)




# ============================================================
# STRATEGY 1: PREPROCESSING PIPELINES + PLSR
# ============================================================

# ------------------------------------------------------------
# 1) MSC (Multiplicative Scatter Correction)
#    leak-free: fit on train only
# ------------------------------------------------------------
msc_fit <- function(X_train) {
  list(ref = colMeans(X_train))
}

msc_transform <- function(X, obj) {
  
  ref <- obj$ref
  Xc <- matrix(NA_real_, nrow(X), ncol(X))
  
  for (i in 1:nrow(X)) {
    fit <- lm(X[i, ] ~ ref)
    Xc[i, ] <- (X[i, ] - coef(fit)[1]) / coef(fit)[2]
  }
  
  Xc
}


# ------------------------------------------------------------
# 2) ATOMIC PREPROCESSING STEPS
# ------------------------------------------------------------
prep_steps <- list(
  
  raw = list(
    fit = function(X) list(),
    transform = function(X, obj) X
  ),
  
  snv = list(
    fit = function(X) list(),
    transform = function(X, obj)
      prospectr::standardNormalVariate(X)
  ),
  
  msc = list(
    fit = function(X) msc_fit(X),
    transform = function(X, obj)
      msc_transform(X, obj)
  ),
  
  sg1 = list(
    fit = function(X) list(),
    transform = function(X, obj)
      prospectr::savitzkyGolay(X, m = 1, p = 2, w = 11)
  ),
  
  sg2 = list(
    fit = function(X) list(),
    transform = function(X, obj)
      prospectr::savitzkyGolay(X, m = 2, p = 2, w = 11)
  )
)


# ------------------------------------------------------------
# 3) PREPROCESSING PIPELINES
#    (order = execution order)
# ------------------------------------------------------------
prep_pipelines <- list(
  
  raw        = c("raw"),
  
  snv        = c("snv"),
  msc        = c("msc"),
  
  sg1        = c("sg1"),
  sg2        = c("sg2"),
  
  snv_sg1    = c("snv", "sg1"),
  snv_sg2    = c("snv", "sg2"),
  
  msc_sg1    = c("msc", "sg1"),
  msc_sg2    = c("msc", "sg2")
)


# ------------------------------------------------------------
# 4) PIPELINE ENGINE (LEAK-FREE)
# ------------------------------------------------------------
fit_pipeline <- function(X_train, pipeline) {
  
  objs <- list()
  Xtmp <- X_train
  
  for (step in pipeline) {
    obj <- prep_steps[[step]]$fit(Xtmp)
    Xtmp <- prep_steps[[step]]$transform(Xtmp, obj)
    objs[[step]] <- obj
  }
  
  list(objs = objs)
}


apply_pipeline <- function(X, pipeline_obj, pipeline) {
  
  Xtmp <- X
  
  for (step in pipeline) {
    obj <- pipeline_obj$objs[[step]]
    Xtmp <- prep_steps[[step]]$transform(Xtmp, obj)
  }
  
  Xtmp
}


# ------------------------------------------------------------
# 5) RUN STRATEGY 1
# ------------------------------------------------------------
res_s1  <- list()
pred_s1 <- list()

for (nm in names(prep_pipelines)) {
  
  pipe <- prep_pipelines[[nm]]
  
  # ---- fit ONLY on calibration set ----
  pipe_obj <- fit_pipeline(X_cal, pipe)
  
  Xtr <- as.matrix(apply_pipeline(X_cal, pipe_obj, pipe))
  Xte <- as.matrix(apply_pipeline(X_te,  pipe_obj, pipe))
  
  # ----------------------------------------------------------
  # Robust spectral column name handling
  # (SG derivatives reduce edge wavelengths)
  # ----------------------------------------------------------
  spec_names_nm <- spec_cols
  
  if (ncol(Xtr) != length(spec_cols)) {
    
    drop <- length(spec_cols) - ncol(Xtr)
    
    if (drop %% 2 == 0) {
      d <- drop / 2
      spec_names_nm <- spec_cols[(1 + d):(length(spec_cols) - d)]
    } else {
      spec_names_nm <- spec_cols[seq_len(ncol(Xtr))]
    }
  }
  
  cat("Pipeline:", nm,
      "| n_features:", ncol(Xtr),
      "| max_comp:", 30, "\n")
  
  # ---- PLSR ----
  out <- run_plsr(
    Xtr, y_cal,
    Xte, y_te,
    folds,
    spec_names_nm,
    max_comp = 30
  )
  
  res_s1[[nm]] <- out$metrics %>%
    mutate(
      strategy = "S1_Preprocessing+PLSR",
      variant  = nm,
      ncomp    = out$opt_ncomp
    )
  
  pred_s1[[nm]] <- out$pred
}


# ------------------------------------------------------------
# 6) COLLECT RESULTS
# ------------------------------------------------------------
s1_tbl <- bind_rows(res_s1) %>%
  arrange(RMSE)

print(s1_tbl)

write.csv(
  s1_tbl,
  file.path(OUTDIR, "strategy1_preprocessing_results.csv"),
  row.names = FALSE
)


# ------------------------------------------------------------
# 7) BEST VARIANT PLOT
# ------------------------------------------------------------
best_s1_variant <- s1_tbl$variant[1]
best_s1_ncomp   <- s1_tbl$ncomp[1]

p_s1 <- plot_obs_pred(
  y_te,
  pred_s1[[best_s1_variant]],
  paste0(
    "Strategy 1: ",
    best_s1_variant,
    " + PLSR (ncomp=", best_s1_ncomp, ")"
  )
)

ggsave(
  file.path(
    OUTDIR,
    paste0("strategy1_best_", best_s1_variant, "_obs_pred.png")
  ),
  p_s1,
  width = 6.5,
  height = 5,
  dpi = 200
)




# ============================================================
# 12) STRATEGY 2: ALTERNATIVE ALGORITHMS (RF + SVR)
# using BEST preprocessing from Strategy 1
# ============================================================

# ------------------------------------------------------------
# 1) Select best preprocessing pipeline from Strategy 1
# ------------------------------------------------------------
best_prep <- s1_tbl$variant[1]

cat("Best preprocessing from Strategy 1:", best_prep, "\n")

pipe <- prep_pipelines[[best_prep]]

# ------------------------------------------------------------
# 2) Apply preprocessing (LEAK-FREE)
# ------------------------------------------------------------
pipe_obj <- fit_pipeline(X_cal, pipe)

X_cal_best <- as.matrix(apply_pipeline(X_cal, pipe_obj, pipe))
X_te_best  <- as.matrix(apply_pipeline(X_te,  pipe_obj, pipe))


# ------------------------------------------------------------
# 3) Handle wavelength names after SG trimming
# ------------------------------------------------------------
spec_names_nm <- spec_cols

if (ncol(X_cal_best) != length(spec_cols)) {
  
  drop <- length(spec_cols) - ncol(X_cal_best)
  
  if (drop %% 2 == 0) {
    d <- drop / 2
    spec_names_nm <- spec_cols[(1 + d):(length(spec_cols) - d)]
  } else {
    spec_names_nm <- spec_cols[seq_len(ncol(X_cal_best))]
  }
}

# ------------------------------------------------------------
# 4) Build modeling data frames
# ------------------------------------------------------------
cal_df <- data.frame(SOC = y_cal, X_cal_best)
colnames(cal_df)[-1] <- spec_names_nm

te_df <- data.frame(SOC = y_te, X_te_best)
colnames(te_df)[-1] <- spec_names_nm


# ------------------------------------------------------------
# 5) Cross-validation setup
# ------------------------------------------------------------
ctrl <- trainControl(
  method = "cv",
  number = 5
)


# ------------------------------------------------------------
# 6) RANDOM FOREST
# ------------------------------------------------------------
set.seed(SEED)

rf_fit <- train(
  SOC ~ .,
  data = cal_df,
  method = "rf",
  trControl = ctrl,
  tuneLength = 8,
  ntree = 500
)

rf_pred <- predict(rf_fit, newdata = te_df)

rf_met <- metrics_reg(y_te, rf_pred) %>%
  mutate(
    strategy = "S2_AltAlgorithms",
    variant  = paste0("RandomForest_", best_prep),
    ncomp    = NA
  )


# ------------------------------------------------------------
# 7) SUPPORT VECTOR REGRESSION (RBF)
# ------------------------------------------------------------
set.seed(SEED)

svr_fit <- train(
  SOC ~ .,
  data = cal_df,
  method = "svmRadial",
  trControl = ctrl,
  tuneLength = 10,
  preProcess = c("center", "scale")
)

svr_pred <- predict(svr_fit, newdata = te_df)

svr_met <- metrics_reg(y_te, svr_pred) %>%
  mutate(
    strategy = "S2_AltAlgorithms",
    variant  = paste0("SVR_RBF_", best_prep),
    ncomp    = NA
  )


# ------------------------------------------------------------
# 8) Collect results
# ------------------------------------------------------------
s2_tbl <- bind_rows(rf_met, svr_met) %>%
  arrange(RMSE)

print(s2_tbl)

write.csv(
  s2_tbl,
  file.path(OUTDIR, "strategy2_alt_algorithms_results.csv"),
  row.names = FALSE
)


# ------------------------------------------------------------
# 9) Best model plot
# ------------------------------------------------------------
best_s2_variant <- s2_tbl$variant[1]

best_s2_pred <- if (grepl("RandomForest", best_s2_variant)) {
  rf_pred
} else {
  svr_pred
}

p_s2 <- plot_obs_pred(
  y_te,
  best_s2_pred,
  paste0("Strategy 2: ", best_s2_variant, " — Test")
)

ggsave(
  file.path(
    OUTDIR,
    paste0("strategy2_best_", best_s2_variant, "_obs_pred.png")
  ),
  p_s2,
  width = 6.5,
  height = 5,
  dpi = 200
)




















# -------------------------
# 10) CLEANUP
# -------------------------

stopCluster(cl)
registerDoSEQ()



