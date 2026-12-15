"""
Mesenchymal dedifferentiated and ISG-high cells vs the Healthy Tissue Atlas (HTA), step 1: pseudobulk.
Raw counts are summed per sample x epithelial subset x condition and combined with the HTA pseudobulks on shared genes.
Also writes the % of ATC and PTC cells of each subset expressing each gene.
Step 2: mesench_vs_HTA_DESeq2.R and isg_vs_HTA_DESeq2.R. Run from the repository root:
    python analysis/DE/mesench_vs_HTA_prep.py
"""
import os, sys
import numpy as np, pandas as pd
import scanpy as sc, anndata as ad
import scipy.sparse as sp
sys.path.append('functions')
from python_functions import pseudobulk

EPI     = "data/epithelial_cells.h5ad"
HTA_PB  = "data/HTA/healthy_atlas_pb_pseudobulk_counts.h5ad"
OUT     = "data/DE/mesench_vs_HTA"
OUT_ISG = "data/DE/isg_vs_HTA"
CLUSTER = "annotation"
os.makedirs(OUT, exist_ok=True); os.makedirs(OUT_ISG, exist_ok=True)

data = sc.read_h5ad(EPI)
data.X = data.layers['counts']                                          # raw counts for pseudobulk

# pseudobulk epithelial cells (sample x subset x condition), then combine with the HTA pseudobulks
pseudobulk(data, sample_label='sample', cluster_label=CLUSTER, extra_var='condition',
           additional_metadata=['source', 'condition'], save_path=f"{OUT}/epithelial_pb")
healthy = sc.read_h5ad(HTA_PB)
epi = sc.read_h5ad(f"{OUT}/epithelial_pb_pseudobulk_counts.h5ad")
common = list(set(healthy.var_names) & set(epi.var_names))
healthy = healthy[:, common].copy(); epi = epi[:, common].copy()
epi.obs['object'] = 'epithelial'
healthy.obs['condition'] = 'healthy'; healthy.obs['object'] = 'HTA'
combined = ad.concat([healthy, epi], join='inner', axis=0)
combined.write(f"{OUT}/mesench_w_HTA_pb.h5ad")
print(f"[SAVED] {OUT}/mesench_w_HTA_pb.h5ad ({combined.n_obs} pseudobulks x {combined.n_vars} genes)", flush=True)

# % of ATC / PTC cells of each subset expressing each gene (expression coverage)
C = data.layers['counts']
if not sp.issparse(C): C = sp.csr_matrix(C)
for target, out, tag in [('Mesenchymal_dediff', OUT, 'Mesench'), ('ISG_high', OUT_ISG, 'ISG_high')]:
    for cond in ['ATC', 'PTC']:
        m = ((data.obs[CLUSTER].astype(str) == target) & (data.obs['condition'].astype(str) == cond)).values
        n = int(m.sum())
        pct = (np.asarray((C[m] > 0).sum(0)).ravel() / n * 100) if n else np.zeros(data.n_vars)
        pd.DataFrame({'gene': data.var_names, 'percent_non_zero_cells': np.round(pct, 2)}).to_csv(
            f"{out}/pct_{cond}_{tag}.csv", index=False)
        print(f"[PCT] {cond} {target}: {n} cells", flush=True)
