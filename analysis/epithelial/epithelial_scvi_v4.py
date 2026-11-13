"""
ATC/PTC revisions — v4 MAIN EPITHELIAL. STEP 2 of 3: scVI re-embedding.

Cell set + HVG come from step 1 (new_epi_barcodes.csv, hvg_sample_500.csv).
scVI: batch_key='sample', categorical_covariate_keys=['modality'], HVG subset,
n_layers=2/n_latent=30/500 epochs. Leiden resolution 0.5 (this run's change).
Run: GPU, brownlab_cpu_env.
"""
import os, gc
import numpy as np
import scipy.sparse as sp
import scanpy as sc
import anndata as ad
import scvi
import pandas as pd

REV     = "data/revisions"
V2      = f"{REV}/epithelial_scsn_scvi_v2/epithelial_scsn_integrated.h5ad"
OUT_DIR = f"{REV}/epithelial_scsn_scvi_v4"
HVG_CSV = os.path.join(OUT_DIR, "hvg_sample_500.csv")
BC_CSV  = os.path.join(OUT_DIR, "new_epi_barcodes.csv")

SOURCE_COL, SN_SOURCE = "source", "RM_internal"
SCVI_BATCH_KEY, SCVI_COVARS = "sample", ["modality"]
N_LAYERS, N_LATENT, MAX_EPOCHS, LEIDEN_RES = 2, 30, 500, 0.5
MODEL_DIR = os.path.join(OUT_DIR, "scvi_model")
OUT_H5AD  = os.path.join(OUT_DIR, "epithelial_scsn_integrated.h5ad")


def looks_normalized(X, n=500):
    S = X[:n]; S = S.toarray() if sp.issparse(S) else np.asarray(S)
    return S.size > 0 and not np.allclose(S, np.round(S))


bc = set(pd.read_csv(BC_CSV, header=None)[0].astype(str))
print(f"[LOAD] backed read {V2}; subset to {len(bc)} new-epi barcodes", flush=True)
adata = ad.read_h5ad(V2, backed="r")
data = adata[adata.obs_names.isin(bc)].to_memory()
del adata; gc.collect()
print(f"[SUBSET] {data.n_obs} x {data.n_vars}", flush=True)

data.obs["modality"] = np.where(data.obs[SOURCE_COL].astype(str) == SN_SOURCE, "sn", "sc")
data.obs["modality"] = data.obs["modality"].astype("category")
print("[VALUE_COUNTS] modality:\n", data.obs["modality"].value_counts(), flush=True)

if "counts" not in data.layers:
    data.layers["counts"] = (data.raw[:, data.var_names].X.copy()
                             if data.raw is not None and data.raw.n_vars == data.n_vars else data.X.copy())
if looks_normalized(data.X):
    print("[NORM] .X already normalized+log1p -> keep", flush=True)
else:
    print("[NORM] normalizing", flush=True); sc.pp.normalize_total(data, target_sum=1e4); sc.pp.log1p(data)

for k in ["X_scVI", "X_umap", "X_pca", "X_pca_harmony",
          "pca_harmony_knn_distances", "pca_harmony_knn_indices"]:
    if k in data.obsm:
        del data.obsm[k]

hvg = pd.read_csv(HVG_CSV, header=None)[0].astype(str).tolist()
present = [g for g in hvg if g in data.var_names]
print(f"[HVG] {len(hvg)} in CSV, {len(present)} present", flush=True)
data.var["highly_variable"] = data.var_names.isin(present)

data_hvg = data[:, data.var["highly_variable"]].copy()
print(f"[SCVI] temp HVG object: {data_hvg.n_obs} x {data_hvg.n_vars}", flush=True)
scvi.model.SCVI.setup_anndata(data_hvg, layer="counts",
                              batch_key=SCVI_BATCH_KEY, categorical_covariate_keys=SCVI_COVARS)
model = scvi.model.SCVI(data_hvg, n_layers=N_LAYERS, n_latent=N_LATENT, gene_likelihood="nb")
print(f"[SCVI] training max_epochs={MAX_EPOCHS} (batch={SCVI_BATCH_KEY}, covars={SCVI_COVARS})", flush=True)
model.train(max_epochs=MAX_EPOCHS, early_stopping=True)

os.makedirs(OUT_DIR, exist_ok=True)
model.save(MODEL_DIR, overwrite=True)
print(f"[SCVI] model -> {MODEL_DIR}", flush=True)
data.obsm["X_scVI"] = model.get_latent_representation()
del data_hvg, model; gc.collect()

print("[EMBED] neighbors + UMAP", flush=True)
sc.pp.neighbors(data, use_rep="X_scVI"); sc.tl.umap(data)
cl = f"leiden_scvi_{LEIDEN_RES}"
sc.tl.leiden(data, resolution=LEIDEN_RES, key_added=cl, flavor="igraph", n_iterations=-1)
print(f"[LEIDEN] res={LEIDEN_RES} -> {data.obs[cl].nunique()} clusters", flush=True)

data.write_h5ad(OUT_H5AD)
print(f"[SAVED] {OUT_H5AD}\n[DONE]", flush=True)
