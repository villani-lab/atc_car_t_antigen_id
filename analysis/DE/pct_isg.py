"""% of ISG_high cells expressing each gene, per condition (for the ISG_high HTA DE)."""
import os, numpy as np, pandas as pd, scipy.sparse as sp
import scanpy as sc
EPI = "data/revisions/epithelial_scsn_scvi_v5/epithelial_scsn_annotated2.h5ad"
OUT = "data/revisions/isg_high_vs_HTA_v5"
os.makedirs(OUT, exist_ok=True)
CLUSTER, TARGET = "epi_v5_annot", "ISG_high"
data = sc.read_h5ad(EPI)
C = data.layers['counts'] if 'counts' in data.layers else (data.raw.X if data.raw is not None else data.X)
if not sp.issparse(C): C = sp.csr_matrix(C)
for cond in ['ATC', 'PTC']:
    m = ((data.obs[CLUSTER].astype(str) == TARGET) & (data.obs['condition'].astype(str) == cond)).values
    n = int(m.sum())
    pct = (np.asarray((C[m] > 0).sum(0)).ravel() / n * 100) if n else np.zeros(data.n_vars)
    pd.DataFrame({'gene': data.var_names, 'percent_non_zero_cells': np.round(pct, 2)}).to_csv(
        f"{OUT}/pct_{cond}_ISG_high.csv", index=False)
    print(f"[PCT] {cond}: {n} ISG_high cells -> pct_{cond}_ISG_high.csv", flush=True)
print("[DONE]", flush=True)
