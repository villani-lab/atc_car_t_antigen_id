"""Build ATC vs PTC pseudobulk (Mesenchymal_dediff, epi_v5) for the Fig1G volcano.
Sum raw counts per sample; keep samples with >=20 Mesench_dediff cells."""
import os, anndata as ad, numpy as np, pandas as pd, scipy.sparse as sp
V5  = "data/revisions/epithelial_scsn_scvi_v5"
OUT = f"{V5}/mesench_ptc_atc_deseq2"; os.makedirs(OUT, exist_ok=True)
MIN_CELLS = 20

a = ad.read_h5ad(f"{V5}/epithelial_scsn_annotated2.h5ad")
o = a.obs
m = (o['epi_v5_annot'].astype(str) == "Mesenchymal_dediff") & (o['condition'].isin(["ATC","PTC"]))
vc = o.loc[m, 'sample'].astype(str).value_counts()
keep = vc[vc >= MIN_CELLS].index.tolist()
mm = m & o['sample'].astype(str).isin(keep)
print("[pb] samples kept:", len(keep), " cells:", int(mm.sum()), flush=True)

X = a.raw.X                                  # cells x genes, raw counts
genes = list(a.raw.var_names)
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
