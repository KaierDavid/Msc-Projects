
library(caret)
library(dplyr)
library(ggplot2)



# setwd("~/Studium/Master/03_Semester/imaging&nonimaging/assignment")  # run scripts from the project folder instead
lab <- read.csv("data/Spain/Spain_lab.csv")
spc <- read.csv("data/Spain/Spain_spc.csv")

# Struktur anschauen
str(lab)
str(spc)

# =========================
# DATA SPLITTING (5 P) – LUCAS Spain
# =========================

# 1) Reproducibility
SEED <- 42
set.seed(SEED)

# 2) Merge lab + spectra
# lab: ID = SAMPLE_ID
# spc: ID = X
data_all <- merge(lab, spc, by.x = "SAMPLE_ID", by.y = "X")

# 3) Keep only complete SOC
data_all <- data_all %>% filter(!is.na(SOC))

# 4) 70/30 split (stratified on SOC)
train_idx <- createDataPartition(y = data_all$SOC, p = 0.70, list = FALSE)

calib <- data_all[train_idx, , drop = FALSE]     # ~70%
test  <- data_all[-train_idx, , drop = FALSE]    # ~30% (independent test)

# 5) Fix the test set forever (save split info)
split_info <- list(
  seed = SEED,
  id_lab = "SAMPLE_ID",
  id_spc = "X",
  n_full  = nrow(data_all),
  n_calib = nrow(calib),
  n_test  = nrow(test),
  train_idx = train_idx
)
saveRDS(split_info, file = "split_info_spain.rds")
write.csv(test, "test_set_fixed_spain.csv", row.names = FALSE)

# 6) Demonstrate representativeness (SOC stats)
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

# 7) Visual checks (SOC distributions)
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
print(p_hist)

p_dens <- bind_rows(
  tibble(Set="Full",  SOC=data_all$SOC),
  tibble(Set="Calib", SOC=calib$SOC),
  tibble(Set="Test",  SOC=test$SOC)
) %>%
  ggplot(aes(x = SOC, linetype = Set)) +
  geom_density(linewidth = 1) +
  theme_minimal() +
  labs(title = "SOC density comparison",
       x = "SOC", y = "Density")
print(p_dens)

p_dens_log <- bind_rows(
  tibble(Set="Full",  SOC=data_all$SOC),
  tibble(Set="Calib", SOC=calib$SOC),
  tibble(Set="Test",  SOC=test$SOC)
) %>%
  ggplot(aes(x = SOC, color = Set)) +
  geom_density(linewidth = 1) +
  scale_x_log10() +
  theme_minimal() +
  labs(title = "SOC density comparison (log scale)",
       x = "SOC (log scale)", y = "Density")

print(p_dens_log)

p_box <- bind_rows(
  tibble(Set="Full",  SOC=data_all$SOC),
  tibble(Set="Calib", SOC=calib$SOC),
  tibble(Set="Test",  SOC=test$SOC)
) %>%
  ggplot(aes(x = Set, y = SOC)) +
  geom_boxplot() +
  theme_minimal() +
  labs(title = "SOC boxplots: Full vs Calibration vs Test",
       x = "", y = "SOC")
print(p_box)

# 8) Optional statistical support (nice to mention in report)
t_calib <- t.test(calib$SOC, data_all$SOC)
t_test  <- t.test(test$SOC,  data_all$SOC)
ks_calib <- suppressWarnings(ks.test(calib$SOC, data_all$SOC))
ks_test  <- suppressWarnings(ks.test(test$SOC,  data_all$SOC))

cat("\nT-test Calib vs Full p =", t_calib$p.value, "\n")
cat("T-test Test  vs Full p =", t_test$p.value,  "\n")
cat("KS test Calib vs Full p =", ks_calib$p.value, "\n")
cat("KS test Test  vs Full p =", ks_test$p.value,  "\n")

# =========================
# BASELINE MODEL (PLSR) – no preprocessing
# VNIR 500–2499 nm (2 nm)
# Target: SOC
# =========================

library(pls)
library(dplyr)
library(ggplot2)

# --- 1) Select spectral columns (X500 ... X2498) ---
spec_cols <- names(calib)[grepl("^X\\d+$", names(calib))]   # catches X500 etc.
wavs <- as.numeric(sub("^X", "", spec_cols))
keep <- which(wavs >= 500 & wavs <= 2499)
spec_cols <- spec_cols[keep]
wavs <- wavs[keep]

# sanity checks
stopifnot("SOC" %in% names(calib))
stopifnot(length(spec_cols) > 900)  # should be ~1000 columns

# --- 2) Build calibration + test data frames for pls() ---
calib_pls <- calib %>% dplyr::select(SOC, all_of(spec_cols))
test_pls  <- test  %>% dplyr::select(SOC, all_of(spec_cols))

# --- 3) Fit PLSR with internal CV to pick ncomp ---
# Note: "no spectral preprocessing" => use raw reflectance as is.
# We still center/scale? For strict baseline, keep default: center=TRUE, scale=FALSE.
# (Centering is typical for PLS; if your course defines "no preprocessing" as also no centering,
# set center = FALSE. Usually centering is allowed as model-internal.)
set.seed(SEED)  # ensure CV reproducible

max_comp <- 30  # safe upper bound; you can raise to 40 if you want
pls_fit <- plsr(
  SOC ~ .,
  data = calib_pls,
  ncomp = max_comp,
  validation = "CV",
  segments = 10,       # 10-fold CV
  center = TRUE,
  scale = FALSE
)

# --- 4) Choose optimal number of components (min CV RMSEP) ---
rmsep_obj <- RMSEP(pls_fit)

# CV-RMSEP (für (Intercept), 1 comp, ..., 30 comps)
rmsep_cv <- as.numeric(rmsep_obj$val["CV", "SOC", ])

# Optimale Komponentenzahl: Minimum, aber Intercept (Komponente 0) ignorieren
opt_ncomp <- which.min(rmsep_cv[-1])

cat("Optimal number of PLS components (CV-min RMSEP):", opt_ncomp, "\n")

rmsep_df <- data.frame(
  ncomp = 0:(length(rmsep_cv) - 1),
  RMSEP_CV = rmsep_cv
)

ggplot(rmsep_df, aes(x = ncomp, y = RMSEP_CV)) +
  geom_line() +
  geom_point() +
  geom_vline(xintercept = opt_ncomp, linetype = "dashed") +
  theme_minimal() +
  labs(
    title = "PLSR optimization: CV RMSEP vs number of components",
    x = "Number of PLS components",
    y = "RMSEP (CV)"
  )

# --- 5) Predict on independent test set with optimized ncomp ---
pred_test <- as.numeric(predict(pls_fit, newdata = test_pls, ncomp = opt_ncomp))

# --- 6) Validation metrics on test set ---
metrics_reg <- function(obs, pred) {
  obs <- as.numeric(obs); pred <- as.numeric(pred)
  rmse <- sqrt(mean((pred - obs)^2))
  bias <- mean(pred - obs)
  r2 <- 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)
  rpd <- sd(obs) / rmse
  tibble(R2 = r2, RMSE = rmse, Bias = bias, RPD = rpd)
}

m_baseline <- metrics_reg(test_pls$SOC, pred_test)
print(m_baseline)

# --- 7) Observed vs Predicted scatter plot ---
df_scatter <- tibble(
  Observed = test_pls$SOC,
  Predicted = pred_test
)

p_scatter <- ggplot(df_scatter, aes(x = Observed, y = Predicted)) +
  geom_point(alpha = 0.6) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
  theme_minimal() +
  labs(
    title = paste0("Baseline PLSR (ncomp = ", opt_ncomp, ") — Test set"),
    x = "Observed SOC",
    y = "Predicted SOC"
  )
print(p_scatter)

# --- 8) Save outputs (optional, good for reproducibility) ---
write.csv(df_scatter, "baseline_plsr_test_predictions.csv", row.names = FALSE)
saveRDS(pls_fit, "baseline_plsr_model.rds")
write.csv(m_baseline, "baseline_plsr_metrics.csv", row.names = FALSE)

###################################

library(pls)
library(prospectr)
library(caret)
library(dplyr)
library(ggplot2)
library(randomForest)
library(e1071)

# Spektralspalten (X500 ... X2498)
spec_cols <- names(calib)[grepl("^X\\d+$", names(calib))]
wavs <- as.numeric(sub("^X", "", spec_cols))
keep <- which(wavs >= 500 & wavs <= 2499)
spec_cols <- spec_cols[keep]
wavs <- wavs[keep]

# Matrizen
X_cal <- as.matrix(calib[, spec_cols])
y_cal <- calib$SOC
X_te  <- as.matrix(test[, spec_cols])
y_te  <- test$SOC

# Metriken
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
    geom_abline(intercept = 0, slope = 1, linetype="dashed") +
    theme_minimal() +
    labs(title=title, x="Observed SOC", y="Predicted SOC")
}

### Strategie 1 (eine Strategie): Spektral-Preprocessing + PLSR

# ============================================================
# STRATEGY 1: Spectral preprocessing (ONE strategy) + PLSR
# - test several preprocessing methods (counts as ONE strategy)
# - optimize ncomp by CV within calibration
# - evaluate on the FIXED independent test set
# - report R2, RMSE, Bias, RPD
# - plot observed vs predicted for best variant
# ============================================================

library(pls)
library(prospectr)
library(dplyr)
library(ggplot2)

set.seed(SEED)

# ---- Spectral matrices ----
X_cal <- as.matrix(calib[, spec_cols])
y_cal <- calib$SOC
X_te  <- as.matrix(test[,  spec_cols])
y_te  <- test$SOC

# ---- Metrics + plot helper ----
metrics_reg <- function(obs, pred) {
  obs <- as.numeric(obs); pred <- as.numeric(pred)
  rmse <- sqrt(mean((pred - obs)^2))
  bias <- mean(pred - obs)
  r2 <- 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)
  rpd <- sd(obs) / rmse
  tibble(R2 = r2, RMSE = rmse, Bias = bias, RPD = rpd)
}

plot_obs_pred <- function(obs, pred, title) {
  ggplot(tibble(Observed = obs, Predicted = pred), aes(x = Observed, y = Predicted)) +
    geom_point(alpha = 0.6) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
    theme_minimal() +
    labs(title = title, x = "Observed SOC", y = "Predicted SOC")
}

# ---- Robust MSC (no prospectr-version issues) ----
msc_manual <- function(X) {
  X <- as.matrix(X)
  ref <- colMeans(X)
  Xc <- matrix(NA_real_, nrow(X), ncol(X))
  for (i in 1:nrow(X)) {
    fit <- lm(X[i, ] ~ ref)
    Xc[i, ] <- (X[i, ] - coef(fit)[1]) / coef(fit)[2]
  }
  Xc
}

# ---- Preprocessing variants (NO target leakage; same transform for train & test) ----
prep_list <- list(
  raw = function(X) X,
  snv = function(X) prospectr::standardNormalVariate(X),
  msc = function(X) msc_manual(X),
  sg1 = function(X) prospectr::savitzkyGolay(X, m = 1, p = 2, w = 11), # 1st derivative
  sg2 = function(X) prospectr::savitzkyGolay(X, m = 2, p = 2, w = 11)  # 2nd derivative
)

# ---- Settings for PLSR optimization ----
max_comp <- 30
cv_segments <- 10

# ---- Run all variants ----
res_s1 <- list()

for (nm in names(prep_list)) {
  
  Xc <- prep_list[[nm]](X_cal)
  Xt <- prep_list[[nm]](X_te)
  
  # Build data frames for pls::plsr (keep column names!)
  calib_df <- data.frame(SOC = y_cal, Xc)
  colnames(calib_df)[-1] <- spec_cols
  
  test_df <- data.frame(SOC = y_te, Xt)
  colnames(test_df)[-1] <- spec_cols
  
  # Fit PLSR with CV on calibration only
  fit <- plsr(
    SOC ~ .,
    data = calib_df,
    ncomp = max_comp,
    validation = "CV",
    segments = cv_segments,
    center = TRUE,
    scale = FALSE
  )
  
  # Pick ncomp by min CV RMSEP (ignore intercept)
  rmsep_obj <- RMSEP(fit)
  rmsep_cv <- as.numeric(rmsep_obj$val["CV", "SOC", ])  # (Intercept), 1..max_comp
  opt_ncomp <- which.min(rmsep_cv[-1])
  
  # Predict test set with the optimized ncomp
  pred <- as.numeric(predict(fit, newdata = test_df, ncomp = opt_ncomp))
  
  # Metrics on fixed test set
  met <- metrics_reg(y_te, pred) %>%
    mutate(strategy = "S1_Preprocessing+PLSR", variant = nm, ncomp = opt_ncomp)
  
  res_s1[[nm]] <- list(model = fit, pred = pred, metrics = met, rmsep_cv = rmsep_cv)
}

# ---- Summarize results (test metrics) ----
s1_tbl <- bind_rows(lapply(res_s1, \(x) x$metrics)) %>%
  arrange(RMSE)

print(s1_tbl)

# ---- Best variant (lowest RMSE) ----
best_variant <- s1_tbl$variant[1]
best_s1 <- res_s1[[best_variant]]

cat("\nBest Strategy 1 variant:", best_variant,
    " | ncomp =", best_s1$metrics$ncomp, "\n")

print(best_s1$metrics)

# ---- Plot best variant ----
p_best_s1 <- plot_obs_pred(
  y_te,
  best_s1$pred,
  paste0("Strategy 1 (", best_variant, ") — PLSR (ncomp = ", best_s1$metrics$ncomp, ") — Test set")
)
print(p_best_s1)

# ---- (Optional) Save outputs ----
write.csv(s1_tbl, "strategy1_preprocessing_results.csv", row.names = FALSE)
write.csv(
  data.frame(Observed = y_te, Predicted = best_s1$pred),
  paste0("strategy1_best_", best_variant, "_test_predictions.csv"),
  row.names = FALSE
)

#### Strategie 2

# ============================================================
# STRATEGY 2: Alternative Regression Algorithms
# Random Forest + SVR (counts as ONE strategy)
# ============================================================

library(caret)
library(randomForest)
library(e1071)
library(dplyr)
library(ggplot2)

set.seed(SEED)

# Dataframes für caret
cal_df <- data.frame(SOC = y_cal, X_cal)
colnames(cal_df)[-1] <- spec_cols

te_df <- data.frame(SOC = y_te, X_te)
colnames(te_df)[-1] <- spec_cols

# Cross-validation setup
ctrl <- trainControl(method = "cv", number = 5)

# ------------------------------------------------------------
# 1️⃣ Random Forest
# ------------------------------------------------------------
library(randomForest)

set.seed(SEED)

rf_fit <- randomForest(
  x = X_cal,
  y = y_cal,
  ntree = 500,
  mtry = floor(sqrt(ncol(X_cal))),
  importance = TRUE
)

rf_pred <- predict(rf_fit, newdata = X_te)

rf_met <- metrics_reg(y_te, rf_pred) %>%
  mutate(strategy = "S2_AltAlgorithms",
         variant = "RandomForest",
         ncomp = NA)

print(rf_met)

# ------------------------------------------------------------
# 2️⃣ Support Vector Regression (Radial Kernel)
# ------------------------------------------------------------
svr_fit <- train(
  SOC ~ .,
  data = cal_df,
  method = "svmRadial",
  trControl = ctrl,
  tuneLength = 6
)

svr_pred <- predict(svr_fit, newdata = te_df)

svr_met <- metrics_reg(y_te, svr_pred) %>%
  mutate(strategy = "S2_AltAlgorithms",
         variant = "SVR_RBF",
         ncomp = NA)

# ------------------------------------------------------------
# Compare results
# ------------------------------------------------------------
s2_tbl <- bind_rows(rf_met, svr_met) %>%
  arrange(RMSE)

print(s2_tbl)

# Best model auswählen
best_s2_variant <- s2_tbl$variant[1]

best_s2_pred <- if(best_s2_variant == "RandomForest") rf_pred else svr_pred

# Scatterplot
p_best_s2 <- plot_obs_pred(
  y_te,
  best_s2_pred,
  paste0("Strategy 2 (", best_s2_variant, ") — Test set")
)

print(p_best_s2)

# Optional speichern
write.csv(s2_tbl, "strategy2_results.csv", row.names = FALSE)




# ============================================================
# STRATEGY 3: VIP-based Feature Selection + PLSR
# ============================================================
library(pls)
library(dplyr)
library(ggplot2)

set.seed(SEED)

# --- dataframes for pls ---
calib_df <- data.frame(SOC = y_cal, X_cal)
colnames(calib_df)[-1] <- spec_cols

test_df <- data.frame(SOC = y_te, X_te)
colnames(test_df)[-1] <- spec_cols

# --- 1) base PLSR to derive VIP ---
vip_fit <- plsr(
  SOC ~ .,
  data = calib_df,
  ncomp = 30,
  validation = "CV",
  segments = 10,
  center = TRUE,
  scale = FALSE
)

rmsep_cv <- as.numeric(RMSEP(vip_fit)$val["CV", "SOC", ])
opt_ncomp_vip <- which.min(rmsep_cv[-1])
cat("VIP base model ncomp:", opt_ncomp_vip, "\n")

# --- 2) robust VIP function ---
vip_scores <- function(pls_model, ncomp) {
  W <- as.matrix(pls_model$loading.weights)
  T <- as.matrix(pls_model$scores)
  Q <- as.matrix(pls_model$Yloadings)
  
  # make Q = (ncomp x 1)
  if (nrow(Q) == 1 && ncol(Q) > 1) Q <- t(Q)
  
  # safety
  ncomp <- min(ncomp, ncol(W), ncol(T), nrow(Q))
  
  W <- W[, 1:ncomp, drop = FALSE]
  T <- T[, 1:ncomp, drop = FALSE]
  q <- Q[1:ncomp, 1]
  
  SS <- colSums(T^2) * (q^2)
  vip <- sqrt(nrow(W) * rowSums(sweep(W^2, 2, SS, `*`)) / sum(SS))
  as.numeric(vip)
}

# --- 3) compute VIP (THIS must run before the loop) ---
vip <- vip_scores(vip_fit, opt_ncomp_vip)

# quick sanity check
stopifnot(length(vip) == length(spec_cols))

# --- 4) try different feature proportions (Top 5/10/20%) ---
cuts <- c(0.05, 0.10, 0.20)
res_s3 <- list()

for (ct in cuts) {
  k <- ceiling(length(vip) * ct)
  keep_idx <- order(vip, decreasing = TRUE)[1:k]
  keep_cols <- spec_cols[keep_idx]
  
  fit <- plsr(
    SOC ~ .,
    data = calib_df[, c("SOC", keep_cols)],
    ncomp = min(30, k - 1),
    validation = "CV",
    segments = 10,
    center = TRUE,
    scale = FALSE
  )
  
  rmsep2 <- as.numeric(RMSEP(fit)$val["CV", "SOC", ])
  opt2 <- which.min(rmsep2[-1])
  
  pred <- as.numeric(predict(fit, newdata = test_df[, c("SOC", keep_cols)], ncomp = opt2))
  
  met <- metrics_reg(y_te, pred) %>%
    mutate(strategy = "S3_VIP_FeatureSelection",
           variant = paste0("Top_", ct * 100, "%"),
           ncomp = opt2,
           n_features = k)
  
  res_s3[[as.character(ct)]] <- list(model = fit, pred = pred, metrics = met)
}

# --- 5) results table ---
s3_tbl <- bind_rows(lapply(res_s3, \(x) x$metrics)) %>%
  arrange(RMSE)

print(s3_tbl)

# --- 6) plot best variant ---
# Best prediction vector
# 1) Bestes Ergebnis aus Tabelle holen
best_row <- s3_tbl %>% slice(1)
best_variant_s3 <- best_row$variant[1]     # z.B. "Top_20%"
best_nfeat <- best_row$n_features[1]       # z.B. 200

# 2) Passenden ct-Key dynamisch bestimmen (0.05/0.1/0.2 usw.)
# res_s3 keys sind names(res_s3), z.B. "0.05" "0.1" "0.2"
best_ct_key <- names(res_s3)[which.min(s3_tbl$RMSE)]  # sicherster Weg

# 3) Prediction holen
best_s3 <- res_s3[[best_ct_key]]
pred_s3 <- as.numeric(best_s3$pred)

# sanity checks
length(y_te)
length(pred_s3)

# 4) Plot-Datenframe
df_s3 <- data.frame(
  Observed = as.numeric(y_te),
  Predicted = pred_s3
)

library(ggplot2)
ggplot(df_s3, aes(x = Observed, y = Predicted)) +
  geom_point(alpha = 0.6) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
  theme_minimal() +
  labs(
    title = paste0("Strategy 3 (VIP ", best_variant_s3,
                   ", n_features=", best_nfeat, ") — Test set"),
    x = "Observed SOC", y = "Predicted SOC"
  )

