# SAR without supervision – unsupervised urban land-cover mapping

*Course: LiDAR & Microwave Remote Sensing (3rd semester) · group project with Max Werner*

Unsupervised clustering of dual-polarisation Sentinel-1 SAR data (VV, VH) with derived
temporal, radial and topographic features (2022, ascending and descending orbits)
over the city of Dortmund, Germany. The clusters are compared against the official
NRW land-cover map (Landbedeckung NRW).

📄 **Report:** [SAR_without_supervision_report.pdf](SAR_without_supervision_report.pdf)

## Approach

1. **Data preparation** (`clipping.ipynb`): clip the NRW land-cover GeoPackage to the
   Dortmund boundary and rasterise it at 10 m as a reference.
2. **Feature reduction**: none, PCA (15 components) or a PyTorch autoencoder
   (10-dimensional latent space).
3. **Clustering**: k-means, Gaussian mixture models and a self-organising map (MiniSom)
   followed by hierarchical clustering.
4. **Evaluation**: silhouette score, Davies–Bouldin index and cluster composition
   against the reference land cover.

## Key result

Autoencoder + k-means performed best (silhouette 0.339, Davies–Bouldin 1.067). Several
clusters were more than 70–90 % built-up or vegetation, so major urban land-cover
types can be separated from SAR without labelled training data.

## Files

| File | Content |
|------|---------|
| `SAR_without_supervision_report.pdf` | Final report |
| `sar_cluster.py` | Full pipeline as a script (raster merge, reduction, clustering, validation) |
| `analysis.ipynb` | Notebook version with a laptop/HPC switch and sub-sampling |
| `clipping.ipynb` | Reference land-cover preparation (outputs cleared) |
| `environment.yml` | Conda environment |

## Data (not included)

- Sentinel-1 annual feature composites (ASC/DESC + DEM, 2022)
- Landbedeckung NRW (Geobasis NRW), Dortmund city boundary
