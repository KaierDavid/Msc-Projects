#!/usr/bin/env python3

import os
import itertools
import numpy as np
import rasterio
from rasterio.merge import merge
from rasterio.warp import reproject, Resampling
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans, AgglomerativeClustering
from sklearn.mixture import GaussianMixture

import torch
import torch.nn as nn
from torch.utils.data import DataLoader, TensorDataset
from minisom import MiniSom

# ============================================================
# CONFIG
# ============================================================

N_CLUSTERS = 4
REDUCTIONS = ["ae", "pca", "none"]
METHODS = ["som_hierarchical", "gmm", "kmeans"]

N_PCA = 15
N_LATENT = 10

INPUT_FILES = [
    "S1_Annual_Features_ASC_DESC_DEM_2022_CLEAN-0000000000-0000000000.tif",
    "S1_Annual_Features_ASC_DESC_DEM_2022_CLEAN-0000000000-0000003584.tif"
]

MERGED_FILE = "data/S1_Annual_Features_MERGED.tif"
LCC_PATH = "data/clipped_raster.tif"

BASE_OUT = "data/experiments"
os.makedirs(BASE_OUT, exist_ok=True)

# ============================================================
# AUTOENCODER
# ============================================================

class SARAutoencoder(nn.Module):
    def __init__(self, input_dim, latent_dim=10):
        super().__init__()
        self.encoder = nn.Sequential(
            nn.Linear(input_dim, 64), nn.ReLU(),
            nn.Linear(64, 32), nn.ReLU(),
            nn.Linear(32, latent_dim)
        )
        self.decoder = nn.Sequential(
            nn.Linear(latent_dim, 32), nn.ReLU(),
            nn.Linear(32, 64), nn.ReLU(),
            nn.Linear(64, input_dim)
        )

    def forward(self, x):
        latent = self.encoder(x)
        return self.decoder(latent), latent

# ============================================================
# MERGE IF NECESSARY
# ============================================================

if not os.path.exists(MERGED_FILE):
    src_files = [rasterio.open(fp) for fp in INPUT_FILES]
    mosaic, out_transform = merge(src_files)
    meta = src_files[0].meta.copy()
    meta.update({
        "height": mosaic.shape[1],
        "width": mosaic.shape[2],
        "transform": out_transform
    })
    with rasterio.open(MERGED_FILE, "w", **meta) as dst:
        dst.write(mosaic)
    for s in src_files: s.close()
    print("[INFO] Merged raster written.")

# ============================================================
# READ DATA
# ============================================================

with rasterio.open(MERGED_FILE) as src:
    feature_cube = src.read().astype(np.float32)
    profile = src.profile
    nodata = src.nodata

bands, H, W = feature_cube.shape

valid_mask = np.all(np.isfinite(feature_cube), axis=0)
if nodata is not None:
    valid_mask &= np.all(feature_cube != nodata, axis=0)

X = feature_cube.reshape(bands, H*W).T
valid_flat = valid_mask.flatten()
X_valid = X[valid_flat]
nan_mask = np.any(~np.isfinite(X_valid), axis=1)
X_valid = X_valid[~nan_mask]

print(f"[INFO] Valid pixels: {X_valid.shape[0]}")

# ============================================================
# SCALE SAR + COORDS
# ============================================================

sar_scaler = StandardScaler()
X_sar_scaled = sar_scaler.fit_transform(X_valid)

rows, cols = np.indices((H, W))
x_coords = rows.flatten()[valid_flat][~nan_mask].reshape(-1, 1)
y_coords = cols.flatten()[valid_flat][~nan_mask].reshape(-1, 1)

coords_scaled = StandardScaler().fit_transform(
    np.hstack([x_coords, y_coords])
)
coords_scaled *= 0.2

# ============================================================
# LCC ALIGNMENT (ONCE)
# ============================================================

with rasterio.open(LCC_PATH) as lcc_src:
    lcc_resampled = np.zeros((H, W), dtype=lcc_src.dtypes[0])

    reproject(
        source=rasterio.band(lcc_src, 1),
        destination=lcc_resampled,
        src_transform=lcc_src.transform,
        src_crs=lcc_src.crs,
        dst_transform=profile['transform'],
        dst_crs=profile['crs'],
        resampling=Resampling.nearest
    )

lcc_flat = lcc_resampled.flatten()[valid_flat][~nan_mask]

lcc_map = {1: "water", 2: "built_up", 3: "vegetation", 4: "bare"}

# ============================================================
# REDUCTION FUNCTION
# ============================================================

def reduce_features(method):

    if method == "ae":
        device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
        model = SARAutoencoder(X_sar_scaled.shape[1], N_LATENT).to(device)

        optimizer = torch.optim.Adam(model.parameters(), lr=0.001)
        criterion = nn.MSELoss()

        loader = DataLoader(
            TensorDataset(torch.FloatTensor(X_sar_scaled)),
            batch_size=4096,
            shuffle=True
        )

        model.train()
        for epoch in range(20):
            for batch in loader:
                x = batch[0].to(device)
                optimizer.zero_grad()
                rec, _ = model(x)
                loss = criterion(rec, x)
                loss.backward()
                optimizer.step()

        model.eval()
        with torch.no_grad():
            _, latent = model(torch.FloatTensor(X_sar_scaled).to(device))
        X_reduced = latent.cpu().numpy()

    elif method == "pca":
        pca = PCA(n_components=N_PCA, random_state=42)
        X_reduced = pca.fit_transform(X_sar_scaled)

    else:
        X_reduced = X_sar_scaled

    return np.hstack([X_reduced, coords_scaled])

# ============================================================
# SOM + HIERARCHICAL
# ============================================================

def run_som_hierarchical(X_final):

    som_x, som_y = 15, 15
    sample_size = min(500000, X_final.shape[0])
    idx = np.random.choice(X_final.shape[0], sample_size, replace=False)
    X_sample = X_final[idx]

    som = MiniSom(som_x, som_y, X_final.shape[1],
                  sigma=1.5, learning_rate=0.5, random_seed=42)
    som.pca_weights_init(X_sample)
    som.train_batch(X_sample, num_iteration=20000)

    weights = som.get_weights().reshape(-1, X_final.shape[1])

    hier = AgglomerativeClustering(n_clusters=N_CLUSTERS, linkage="ward")
    neuron_labels = hier.fit_predict(weights)

    winners = np.array([som.winner(x) for x in X_final])
    flat_bmu = winners[:, 0]*som_y + winners[:, 1]

    return neuron_labels[flat_bmu]

# ============================================================
# EXPERIMENT LOOP
# ============================================================

for red_method, clust_method in itertools.product(REDUCTIONS, METHODS):

    print(f"\n[RUN] Reduction={red_method}, Clustering={clust_method}")

    exp_name = f"{red_method}_{clust_method}"
    exp_dir = os.path.join(BASE_OUT, exp_name)
    os.makedirs(exp_dir, exist_ok=True)

    X_final = reduce_features(red_method)

    if clust_method == "kmeans":
        labels = KMeans(N_CLUSTERS, random_state=42, n_init=10).fit_predict(X_final)

    elif clust_method == "gmm":
        model = GaussianMixture(N_CLUSTERS, random_state=42)
        labels = model.fit_predict(X_final)

    elif clust_method == "som_hierarchical":
        labels = run_som_hierarchical(X_final)

    # ---------- Rebuild raster ----------
    out_labels = np.full(H*W, -1, dtype=np.int16)
    valid_indices = np.where(valid_flat)[0][~nan_mask]
    out_labels[valid_indices] = labels
    out_labels = out_labels.reshape(H, W)

    out_profile = profile.copy()
    out_profile.update(dtype=rasterio.int16, count=1, nodata=-1)

    tif_path = os.path.join(exp_dir, "clusters.tif")
    with rasterio.open(tif_path, "w", **out_profile) as dst:
        dst.write(out_labels, 1)

    # ---------- Plot ----------
    plt.figure(figsize=(8, 8))
    plt.imshow(np.ma.masked_equal(out_labels, -1),
               cmap=plt.get_cmap("tab10", N_CLUSTERS),
               vmin=0, vmax=N_CLUSTERS-1)
    plt.axis("off")
    plt.title(exp_name)
    plt.colorbar()
    plt.savefig(os.path.join(exp_dir, "cluster_map.png"), dpi=300)
    plt.close()

    # ---------- Feature stats ----------
    df_stats = pd.DataFrame(X_valid)
    df_stats["cluster"] = labels
    df_stats.groupby("cluster").agg(["mean", "std"])\
        .to_csv(os.path.join(exp_dir, "feature_stats.csv"))

    # ---------- LCC validation ----------
    val_df = pd.DataFrame({
        "cluster": labels,
        "lcc_code": lcc_flat
    })
    val_df = val_df[val_df["lcc_code"] != 0]
    val_df["lcc_name"] = val_df["lcc_code"].map(lcc_map)

    ct = pd.crosstab(val_df["cluster"], val_df["lcc_name"],
                     normalize="index") * 100

    ct.to_csv(os.path.join(exp_dir, "lcc_composition_pct.csv"))

print("\n[DONE] All experiments completed.")