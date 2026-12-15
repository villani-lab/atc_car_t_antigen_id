"""
ATC vs PTC within mesenchymal dedifferentiated cells, step 1: pseudobulk (raw counts summed per patient; patients with
>= 20 such cells). Step 2: mesench_ATC_vs_PTC_DESeq2.R. Run from the repository root:
    python analysis/DE/mesench_ATC_vs_PTC_pseudobulk.py
"""
import os, anndata as ad, numpy as np, pandas as pd, scipy.sparse as sp
OUT = "data/DE/mesench_ATC_vs_PTC"; os.makedirs(OUT, exist_ok=True)
MIN_CELLS = 20

a = ad.read_h5ad("data/epithelial_cells.h5ad")
o = a.obs
m = (o['annotation'].astype(str) == "Mesenchymal_dediff") & (o['condition'].isin(["ATC","PTC"]))
vc = o.loc[m, 'sample'].astype(str).value_counts()
keep = vc[vc >= MIN_CELLS].index.tolist()
mm = m & o['sample'].astype(str).isin(keep)
print("[pb] samples kept:", len(keep), " cells:", int(mm.sum()), flush=True)

X = a.layers['counts']                       # cells x genes, raw counts
genes = list(a.var_names)
idx = np.where(mm.values)[0]
Xs = X[idx]
Xs = Xs.tocsr() if sp.issparse(Xs) else sp.csr_matrix(Xs)
samp = o.loc[mm, 'sample'].astype(str).values
samps = sorted(set(samp))
pb = np.zeros((len(samps), Xs.shape[1]))
for i, s in enumerate(samps):
    pb[i] = np.asarray(Xs[np.where(samp == s)[0]].sum(0)).ravel()
pbdf = pd.DataFrame(np.rint(pb.T).astype(int), index=genes, columns=samps)   # genes x samples
pbdf.to_csv(f"{OUT}/pseudobulk_counts.csv")

cond = {s: str(o.loc[o['sample'].astype(str) == s, 'condition'].iloc[0]) for s in samps}
pd.DataFrame({'condition': [cond[s] for s in samps]}, index=samps).to_csv(f"{OUT}/coldata.csv")
print("[pb] ATC:", sum(v=='ATC' for v in cond.values()), " PTC:", sum(v=='PTC' for v in cond.values()), flush=True)
print("[DONE pb] ->", OUT, flush=True)
