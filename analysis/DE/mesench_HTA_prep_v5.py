"""
Prep for Mesenchymal_dediff (ATC/PTC) vs Healthy Tissue Atlas DE.
Adapted from atc_car_t_antigen_id/analysis/prepare_for_DEGs.py.

- pseudobulk our annotated epi v4 object by sample x epi_v5_annot x condition
- concat with the HTA healthy pseudobulk on common genes -> mesench_w_HTA_pb.h5ad
- also compute % of Mesenchymal_dediff cells (per condition) expressing each gene
Run: atc_car_t env (has scanpy + the repo pseudobulk fn).
"""
import os, sys
import numpy as np, pandas as pd
import scanpy as sc, anndata as ad
import scipy.sparse as sp
sys.path.append('functions')
from python_functions import pseudobulk

EPI     = "data/revisions/epithelial_scsn_scvi_v5/epithelial_scsn_annotated2.h5ad"
HTA_PB  = "data/HTA_build/healthy_atlas_pb_pseudobulk_counts.h5ad"
OUT     = "data/revisions/mesench_vs_HTA_v5"
CLUSTER = "epi_v5_annot"
TARGET  = "Mesenchymal_dediff"
os.makedirs(OUT, exist_ok=True)

print(f"[LOAD] {EPI}", flush=True)
data = sc.read_h5ad(EPI)
data.X = data.raw.X if data.raw is not None else data.layers['counts']   # raw counts for pseudobulk

# -- pseudobulk epithelial (sample x cluster x condition) ----------------------
print("[PB] pseudobulking epithelial v4 by sample x epi_v5_annot x condition", flush=True)
pseudobulk(data, sample_label='sample', cluster_label=CLUSTER, extra_var='condition',
           additional_metadata=['source', 'condition'], save_path=f"{OUT}/epithelial_v5_pb")

# -- concat with HTA healthy pseudobulk ----------------------------------------
print(f"[LOAD] HTA pb: {HTA_PB}", flush=True)
healthy = sc.read_h5ad(HTA_PB)
epi = sc.read_h5ad(f"{OUT}/epithelial_v5_pb_pseudobulk_counts.h5ad")
common = list(set(healthy.var_names) & set(epi.var_names))
print(f"[CONCAT] common genes: {len(common)} (healthy {healthy.n_vars}, epi {epi.n_vars})", flush=True)
healthy = healthy[:, common].copy(); epi = epi[:, common].copy()
epi.obs['object'] = 'epithelial'
healthy.obs['condition'] = 'healthy'; healthy.obs['object'] = 'HTA'
combined = ad.concat([healthy, epi], join='inner', axis=0)
combined.write(f"{OUT}/mesench_w_HTA_pb.h5ad")
print(f"[SAVED] {OUT}/mesench_w_HTA_pb.h5ad  ({combined.n_obs} pseudobulks x {combined.n_vars} genes)", flush=True)
print("  obs cols:", list(combined.obs.columns), flush=True)
print("  epithelial cluster values:", sorted(epi.obs['cluster'].astype(str).unique())[:8], flush=True)

# -- % of Mesenchymal_dediff cells expressing each gene, per condition ---------
C = data.layers['counts'] if 'counts' in data.layers else (data.raw.X if data.raw is not None else data.X)
if not sp.issparse(C): C = sp.csr_matrix(C)
for cond in ['ATC', 'PTC']:
    m = ((data.obs[CLUSTER].astype(str) == TARGET) & (data.obs['condition'].astype(str) == cond)).values
    n = int(m.sum())
    pct = (np.asarray((C[m] > 0).sum(0)).ravel() / n * 100) if n else np.zeros(data.n_vars)
    pd.DataFrame({'gene': data.var_names, 'percent_non_zero_cells': np.round(pct, 2)}).to_csv(
        f"{OUT}/pct_{cond}_Mesench.csv", index=False)
    print(f"[PCT] {cond}: {n} Mesenchymal_dediff cells -> pct_{cond}_Mesench.csv", flush=True)
print("[DONE]", flush=True)
