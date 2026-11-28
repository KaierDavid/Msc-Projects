# Soil organic carbon prediction from VNIR spectroscopy

*Course: Imaging & Non-imaging Spectroscopy (3rd semester) · group project with Max Werner*

Prediction of soil organic carbon (SOC) from visible–near-infrared laboratory spectra
of the LUCAS topsoil survey (Spain subset), with a leak-free, reproducible
train/test split.

📄 **Report:** [SOC_prediction_LUCAS_Spain_report.pdf](SOC_prediction_LUCAS_Spain_report.pdf)

## Approach

1. Data split and PLSR baseline on raw spectra (`01_data_split_and_baseline.R`)
2. Spectral preprocessing comparison – Savitzky–Golay derivatives, SNV, MSC –
   combined with PLSR (`02_preprocessing_plsr.R`)
3. Extended strategies including random forest, SVM and ensembles with parallel
   processing (`03_all_strategies.R`)

## Results (test set)

| Strategy | R² | RMSE | RPD |
|----------|----|------|-----|
| Raw spectra + PLSR (baseline) | 0.65 | 11.08 | 1.70 |
| 2nd-derivative Savitzky–Golay + PLSR | **0.68** | **10.62** | **1.78** |
| 1st-derivative Savitzky–Golay + PLSR | 0.67 | 10.82 | 1.74 |
| SNV + PLSR | 0.65 | 11.22 | 1.68 |
| MSC + PLSR | 0.45 | 14.00 | 1.35 |

See `results/` for the full tables.

## Data (not included)

LUCAS topsoil spectral library and lab data (ESDAC, JRC), Spain subset.

## Requirements

R packages: `pls`, `prospectr`, `caret`, `randomForest`, `e1071`, `dplyr`, `tidyr`,
`ggplot2`, `doParallel`.
