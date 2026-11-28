# Earth System Data Science & Remote Sensing – Project Portfolio

**David Saase** · M.Sc. Earth System Data Science and Remote Sensing, Leipzig University

A selection of coursework projects from my Master's programme, covering SAR and
optical/hyperspectral remote sensing, machine learning on Earth observation data,
hydrological modelling and terrestrial biosphere modelling. Projects are listed in
the order I completed them.

| # | Project | Semester | Topics | Content |
|---|---------|----------|--------|---------|
| 01 | [Classifying SIF trend drivers with random forest](01_sif-trend-drivers-random-forest/) | 2nd (SoSe 2025) | Solar-induced fluorescence, ESA Earth System Data Cube, trend analysis, random forest | Report (PDF) |
| 02 | [Hyperspectral data analysis exercises](02_hyperspectral-ml-exercises/) | 3rd (WiSe 2025/26) | Random forest, SVM, dimensionality reduction, PLSR, PROSAIL RTM | R Markdown, PDFs |
| 03 | [Unsupervised land-cover clustering from Sentinel-1 SAR](03_sar-unsupervised-landcover/) | 3rd (WiSe 2025/26) | SAR, Sentinel-1, autoencoder, SOM, GMM, k-means | Python, report (PDF) |
| 04 | [Soil organic carbon prediction from VNIR spectroscopy](04_soc-prediction-vnir-spectroscopy/) | 3rd (WiSe 2025/26) | LUCAS soil spectra, spectral preprocessing, PLSR, ML ensembles | R, report (PDF) |
| 05 | [Warming effects in a boreal forest – QUINCY modelling study](05_quincy-boreal-forest-warming/) | 4th (SoSe 2026) | Terrestrial biosphere modelling, phenology, GPP/NPP, warming scenarios | Report (PDF) |
| 06 | [Hydrological modelling of the Sieg catchment](06_hydrological-modelling-sieg/) | 4th (SoSe 2026) | HBV, GR4J, Sacramento, SCE-UA calibration, climate counterfactuals | R, report (PDF) |

## Ongoing: Master's thesis

*Fire in a warming world: burned area projections with ICON-SPITFIRE and ISIMIP3b forcing.*
I am implementing and running a SPITFIRE-type fire model within the ICON Earth
system model on the DKRZ supercomputer Levante to project burned area under
future climate scenarios. Code will be added once it is in a shareable state.

## Notes

- Group projects: 01 with Anna Schackow and Linus Zander, 03 and 04 with Max Werner,
  06 with Lisa-Marleen Urschel.
- Final reports are included as PDFs where a report was submitted.
- Input data (Sentinel-1 composites, DWD HYRAS grids, LUCAS soil spectra, land-cover
  maps) are not included because of their size and licensing. Each project README
  lists the data sources.
- Hardcoded working directories have been commented out; run scripts from the
  respective project folder.
