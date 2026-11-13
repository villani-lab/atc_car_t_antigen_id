"""% of PTC combined-dediff (Mesench_dediff+ISG_high+cycling+Squamous_transdiff) cells expressing
each gene -> pct_PTC_dediff4.csv. Mirrors the ATC pct block in dediff4_HTA_prep_ATC.py, COND=PTC."""
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp

EPI    = "data/revisions/epithelial_scsn_scvi_v5/epithelial_scsn_annotated2.h5ad"
OUT    = "data/revisions/dediff4_vs_HTA_v5"
DEDIFF = ['Mesenchymal_dediff', 'ISG_high', 'Mesenchymal_dediff_cycling', 'Squamous_transdiff']

print(f"[LOAD] {EPI}", flush=True)
data = sc.read_h5ad(EPI)
annot = data.obs['epi_v5_annot'].astype(str)
C = data.layers['counts'] if 'counts' in data.layers else (data.raw.X if data.raw is not None else data.X)
if not sp.issparse(C): C = sp.csr_matrix(C)
m = (annot.isin(DEDIFF) & (data.obs['condition'].astype(str) == 'PTC')).values
n = int(m.sum())
pct = (np.asarray((C[m] > 0).sum(0)).ravel() / n * 100) if n else np.zeros(data.n_vars)
pd.DataFrame({'gene': data.var_names, 'percent_non_zero_cells': np.round(pct, 2)}).to_csv(
    f"{OUT}/pct_PTC_dediff4.csv", index=False)
print(f"[PCT] PTC: {n} combined-dediff cells -> pct_PTC_dediff4.csv", flush=True)
print("[DONE]", flush=True)
