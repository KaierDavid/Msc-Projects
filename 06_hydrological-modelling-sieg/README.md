# Hydrological modelling of the Sieg catchment

*Course: Hydrological Modelling (4th semester, UFZ/Leipzig University) · group project with Lisa-Marleen Urschel*

Lumped rainfall–runoff modelling of the Sieg catchment (gauge Menden, ~2,830 km²)
in western Germany. The final report compares three conceptual models (HBV, GR4J,
Sacramento) under swapped calibration–validation periods, quantifies parametric
uncertainty, and uses a counterfactual analysis to estimate the effect of
anthropogenic climate change on summer streamflow.

📄 **Report:** [Sieg_streamflow_modelling_report.pdf](Sieg_streamflow_modelling_report.pdf)

The scripts below cover catchment characterisation and the first HBV–GR4J
calibration and comparison.

## Workflow

| Script | Step |
|--------|------|
| `codes/02_catchment_descriptors.R` | Maps of catchment boundary, DEM, slope, land use (CORINE), soil depth, aquifer type |
| `codes/03_catchment_averaged_input.R` | Catchment-averaged daily precipitation and temperature from DWD HYRAS grids (1965–2020) |
| `codes/04_hydrological_signatures.R` | Water balance, flow duration curve, baseflow separation |
| `codes/models/01_HBV_Calibration.R` | HBV (12 parameters) calibrated with SCE-UA on NSE |
| `codes/models/02_GR4J_Calibration.R` | GR4J (4 parameters) calibrated with SCE-UA |
| `codes/models/03_Model_Comparison.R` | Performance comparison and behavioural parameter uncertainty |

Periods: warm-up 1965–1975, calibration 1976–1995, validation 1996–2010.

## Results

| Model | KGE (cal) | NSE (cal) | KGE (val) | NSE (val) |
|-------|-----------|-----------|-----------|-----------|
| HBV   | 0.93 | 0.91 | 0.93 | 0.88 |
| GR4J  | 0.91 | 0.86 | 0.91 | 0.86 |

Full metrics and calibrated parameters are in `results/`, figures in `figures/`.

![HBV performance](figures/HBV_Performance_Timeline.png)

## Data (not included)

DWD HYRAS precipitation and temperature (v6-1), discharge at gauge Menden,
CORINE land cover, DEM, soil depth and aquifer maps.

## Requirements

R packages: `HBV.IANIGLA`, `airGR`, `hydroGOF`, `SoilHyP`, `sf`, `raster`, `ncdf4`,
`lfstat`, `ggplot2`, `ggspatial`, `cowplot`.
