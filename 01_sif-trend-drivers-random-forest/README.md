# Classifying SIF trend drivers with random forest

*Group project with Anna Schackow and Linus Zander (August 2025)*

Global analysis of trends in solar-induced chlorophyll fluorescence (SIF), the
satellite signal most directly linked to photosynthesis, and attribution of those
trends to environmental drivers.

📄 **Report:** [SIF_trend_drivers_report.pdf](SIF_trend_drivers_report.pdf)

## Approach

- **Data:** GOSIF (2000–2021) and ERA5-based climate, hydrological and land-use
  variables from the Earth System Data Cube (ESDC v3.0.2) via ESA's DeepESDL platform
- **Trends:** pixel-wise Theil–Sen slopes with Mann–Kendall significance testing
- **Attribution:** pixel-wise random forest models with annual mean SIF as target;
  covariates grouped into productivity drivers (temperature, radiation, precipitation)
  and stress drivers (e.g. bare-soil evaporation, root-zone moisture); driver
  importance from mean decrease in accuracy

## Key findings

- Strong SIF increases in tropical forests, China, South Sudan and Southeast Asia,
  linked partly to productivity drivers and partly to stress drivers. High SIF can
  signal stress as well as enhanced photosynthesis.
- Declines or stagnation in Australia, the western United States and parts of
  southern Africa, mainly tied to water limitation.
- Mixed patterns in transitional regions such as subtropical South America and the
  Mediterranean.
