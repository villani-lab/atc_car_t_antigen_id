"""
Prep for COMBINED dedifferentiated + squamous
(Mesenchymal_dediff + ISG_high + Mesenchymal_dediff_cycling + Squamous_transdiff)
ATC vs Healthy Tissue Atlas DE. Identical to dediff3_HTA_prep_ATC.py but with Squamous_transdiff
added to the collapsed group.
"""
import os, sys
import numpy as np, pandas as pd
import scanpy as sc, anndata as ad
import scipy.sparse as sp
sys.path.append('functions')
from python_functions import pseudobulk

EPI    = "data/revisions/epithelial_scsn_scvi_v5/epithelial_scsn_annotated2.h5ad"
HTA_PB = "data/HTA_build/healthy_atlas_pb_pseudobulk_counts.h5ad"
OUT    = "data/revisions/dediff4_vs_HTA_v5"
DEDIFF = ['Mesenchymal_dediff', 'ISG_high', 'Mesenchymal_dediff_cycling', 'Squamous_transdiff']
TARGET = "Dediff_combined"
os.makedirs(OUT, exist_ok=True)

print(f"[LOAD] {EPI}", flush=True)
data = sc.read_h5ad(EPI)
data.X = data.raw.X if data.raw is not None else data.layers['counts']   # raw counts for pseudobulk

# collapse the 4 clusters into one group; everything else -> 'other' (filtered out in R)
annot = data.obs['epi_v5_annot'].astype(str)
data.obs['dediff4'] = np.where(annot.isin(DEDIFF), TARGET, 'other')
print("[GROUP] dediff4 counts:", data.obs['dediff4'].value_counts().to_dict(), flush=True)

# -- pseudobulk epithelial (sample x dediff4 x condition) ----------------------
print("[PB] pseudobulking epithelial by sample x dediff4 x condition", flush=True)
pseudobulk(data, sample_label='sample', cluster_label='dediff4', extra_var='condition',
           additional_metadata=['source', 'condition'], save_path=f"{OUT}/epithelial_dediff4_pb")

# -- concat with HTA healthy pseudobulk ----------------------------------------
print(f"[LOAD] HTA pb: {HTA_PB}", flush=True)
healthy = sc.read_h5ad(HTA_PB)
epi = sc.read_h5ad(f"{OUT}/epithelial_dediff4_pb_pseudobulk_counts.h5ad")
common = list(set(healthy.var_names) & set(epi.var_names))
print(f"[CONCAT] common genes: {len(common)} (healthy {healthy.n_vars}, epi {epi.n_vars})", flush=True)
healthy = healthy[:, common].copy(); epi = epi[:, common].copy()
epi.obs['object'] = 'epithelial'
healthy.obs['condition'] = 'healthy'; healthy.obs['object'] = 'HTA'
combined = ad.concat([healthy, epi], join='inner', axis=0)
combined.write(f"{OUT}/dediff4_w_HTA_pb.h5ad")
print(f"[SAVED] {OUT}/dediff4_w_HTA_pb.h5ad  ({combined.n_obs} pseudobulks x {combined.n_vars} genes)", flush=True)

# -- % of combined group ATC cells expressing each gene ------------------------
C = data.layers['counts'] if 'counts' in data.layers else (data.raw.X if data.raw is not None else data.X)
if not sp.issparse(C): C = sp.csr_matrix(C)
m = ((data.obs['dediff4'] == TARGET) & (data.obs['condition'].astype(str) == 'ATC')).values
n = int(m.sum())
pct = (np.asarray((C[m] > 0).sum(0)).ravel() / n * 100) if n else np.zeros(data.n_vars)
pd.DataFrame({'gene': data.var_names, 'percent_non_zero_cells': np.round(pct, 2)}).to_csv(
    f"{OUT}/pct_ATC_dediff4.csv", index=False)
print(f"[PCT] ATC: {n} combined group cells -> pct_ATC_dediff4.csv", flush=True)
print("[DONE]", flush=True)
