"""
Dedifferentiated epithelial cells vs the Healthy Tissue Atlas (HTA), step 1: pseudobulk.
The four dedifferentiated subsets (Mesenchymal_dediff, ISG_high, Mesenchymal_dediff_cycling, Squamous_transdiff) are pooled;
raw counts are summed per sample x group x condition and combined with the HTA pseudobulks on shared genes.
Also writes the % of ATC and PTC dedifferentiated cells expressing each gene. Step 2: dediff_vs_HTA_DESeq2.R.
Run from the repository root: python analysis/DE/dediff_vs_HTA_prep.py
"""
import os, sys
import numpy as np, pandas as pd
import scanpy as sc, anndata as ad
import scipy.sparse as sp
sys.path.append('functions')
from python_functions import pseudobulk

EPI    = "data/epithelial_cells.h5ad"
HTA_PB = "data/HTA/healthy_atlas_pb_pseudobulk_counts.h5ad"
OUT    = "data/DE/dediff_vs_HTA"
DEDIFF = ['Mesenchymal_dediff', 'ISG_high', 'Mesenchymal_dediff_cycling', 'Squamous_transdiff']
TARGET = "Dediff_combined"
os.makedirs(OUT, exist_ok=True)

data = sc.read_h5ad(EPI)
data.X = data.layers['counts']                                          # raw counts for pseudobulk

# pool the four dedifferentiated subsets; everything else -> 'other' (filtered out in step 2)
annot = data.obs['annotation'].astype(str)
data.obs['dediff_group'] = np.where(annot.isin(DEDIFF), TARGET, 'other')

# pseudobulk epithelial cells (sample x group x condition), then combine with the HTA pseudobulks
pseudobulk(data, sample_label='sample', cluster_label='dediff_group', extra_var='condition',
           additional_metadata=['source', 'condition'], save_path=f"{OUT}/epithelial_dediff_pb")
healthy = sc.read_h5ad(HTA_PB)
epi = sc.read_h5ad(f"{OUT}/epithelial_dediff_pb_pseudobulk_counts.h5ad")
common = list(set(healthy.var_names) & set(epi.var_names))
healthy = healthy[:, common].copy(); epi = epi[:, common].copy()
epi.obs['object'] = 'epithelial'
healthy.obs['condition'] = 'healthy'; healthy.obs['object'] = 'HTA'
combined = ad.concat([healthy, epi], join='inner', axis=0)
combined.write(f"{OUT}/dediff_w_HTA_pb.h5ad")
print(f"[SAVED] {OUT}/dediff_w_HTA_pb.h5ad ({combined.n_obs} pseudobulks x {combined.n_vars} genes)", flush=True)

# % of ATC / PTC dedifferentiated cells expressing each gene (expression coverage)
C = data.layers['counts']
if not sp.issparse(C): C = sp.csr_matrix(C)
for cond in ['ATC', 'PTC']:
    m = ((data.obs['dediff_group'] == TARGET) & (data.obs['condition'].astype(str) == cond)).values
    n = int(m.sum())
    pct = (np.asarray((C[m] > 0).sum(0)).ravel() / n * 100) if n else np.zeros(data.n_vars)
    pd.DataFrame({'gene': data.var_names, 'percent_non_zero_cells': np.round(pct, 2)}).to_csv(
        f"{OUT}/pct_{cond}_dediff.csv", index=False)
    print(f"[PCT] {cond}: {n} dedifferentiated cells", flush=True)
