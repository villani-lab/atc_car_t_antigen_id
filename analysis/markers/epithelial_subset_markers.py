"""
Marker genes for the five epithelial subsets (Supplementary Table 6).
Single-cell: Pegasus de_analysis (AUROC). Pseudobulk: raw counts summed per subset x sample (pseudobulks with > 20 cells),
limma one-vs-all moderated t-test, Benjamini-Hochberg adjusted (https://github.com/villani-lab/pseudobulk).
Run from the repository root:
    python analysis/markers/epithelial_subset_markers.py
Writes data/markers/epithelial_subset_markers.h5ad (varm['cluster_markers']).
"""
import os
import numpy as np, pandas as pd
import scanpy as sc
from scipy.sparse import csr_matrix
import pegasus as pg
import pegasusio as io
import pseudobulk as pb

EPI = "data/epithelial_cells.h5ad"
OUT = "data/markers"
CLUSTER_COL, SAMPLE_COV, DE_KEY = "cluster", "sample", "cluster_markers"     # cluster = integer id (1-5) of the epithelial subset in obs["annotation"]


def cluster_markers(adata, cluster_col, de_res_key, sample_cov, pseudobulk_savepath, pseudobulk_raw='counts'):
    data = io.MultimodalData(adata)
    if data.X.dtype != np.float32:
        data.X = csr_matrix(data.X, dtype=np.float32)
    pg.de_analysis(data, cluster=cluster_col, de_key=de_res_key)                           # single-cell markers (AUROC)
    data = data.to_anndata()
    if data.raw is None:
        data.raw = sc.AnnData(X=data[data.obs_names, data.var_names].layers[pseudobulk_raw].astype(np.float64),
                              obs=data.obs[[cluster_col, sample_cov]], var=pd.DataFrame(index=data.var_names.values))
    pb.pseudobulk.calc_pseudobulk_stats(data, pseudobulk_savepath, cluster_col, cluster_col, sample_cov, de_res_key,
                                        oneAVAtab=True, save_format='h5ad', write_excel_files=False)
    return sc.read_h5ad(os.path.join(pseudobulk_savepath, f'{cluster_col}.h5ad'))


os.makedirs(OUT, exist_ok=True)
data = sc.read_h5ad(EPI)
data = cluster_markers(data, CLUSTER_COL, DE_KEY, SAMPLE_COV, OUT)
data.write_h5ad(f"{OUT}/epithelial_subset_markers.h5ad")
print(f"[SAVED] {OUT}/epithelial_subset_markers.h5ad", flush=True)
