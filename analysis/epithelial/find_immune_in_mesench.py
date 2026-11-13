"""
epi_v5 step 1: isolate immune-contaminating cells within epi v4 Mesenchymal_dediff.
Aggressively subcluster on X_scVI and score immune markers; report per-subcluster
immune metrics + save per-cell assignment so we can pick the immune subclusters.
Run: CPU, brownlab_cpu_env.
"""
import os
import numpy as np, pandas as pd, scipy.sparse as sp
import scanpy as sc, anndata as ad

REV = "data/revisions"
OUT = f"{REV}/epi_v5_build"; os.makedirs(OUT, exist_ok=True)
IMMUNE = ['PTPRC', 'CD84', 'CD68', 'CD3E', 'CD3D', 'IL32', 'CCL4', 'CCL3', 'RGS1', 'IL7R']
RES = 2.0

print("[LOAD] epi v4 annotated2", flush=True)
a = sc.read_h5ad(f"{REV}/epithelial_scsn_scvi_v4/epithelial_scsn_annotated2.h5ad")
md = a[a.obs['epi_v4_annot'].astype(str) == 'Mesenchymal_dediff'].copy()
del a
print(f"[SUBSET] Mesenchymal_dediff: {md.n_obs} cells", flush=True)

imm = [g for g in IMMUNE if g in md.var_names]
print(f"[MARKERS] {len(imm)}/{len(IMMUNE)} present: {imm}", flush=True)
sc.tl.score_genes(md, imm, score_name='immune_score', use_raw=False)

print(f"[CLUSTER] neighbors(X_scVI) + leiden res={RES} (aggressive)", flush=True)
sc.pp.neighbors(md, use_rep='X_scVI', n_neighbors=15)
sc.tl.leiden(md, resolution=RES, key_added='sub', flavor='igraph', n_iterations=-1)
print(f"[CLUSTER] {md.obs['sub'].nunique()} subclusters", flush=True)

# per-cell marker detection
Xi = md[:, imm].X
Xi = Xi.toarray() if sp.issparse(Xi) else np.asarray(Xi)
det = pd.DataFrame(Xi > 0, columns=imm, index=md.obs_names)
det['sub'] = md.obs['sub'].values
det['immune_score'] = md.obs['immune_score'].values
det['condition'] = md.obs['condition'].astype(str).values

gb = det.groupby('sub')
summ = pd.DataFrame({'n': gb.size(), 'immune_score': gb['immune_score'].mean()})
for m in imm:
    summ[f'{m}%'] = (gb[m].mean() * 100).round(0)
summ = summ.sort_values('immune_score', ascending=False)
pd.set_option('display.width', 250, 'display.max_columns', 30)
print("\n=== per-subcluster immune metrics (sorted by immune_score) ===", flush=True)
print(summ.round(3).to_string(), flush=True)

# save for downstream set-building
md.obs[['sub', 'immune_score', 'epi_v4_annot', 'condition', 'sample']].to_csv(f"{OUT}/mesench_subcluster_immune.csv")
summ.to_csv(f"{OUT}/mesench_subcluster_immune_summary.csv")
print(f"\n[SAVED] {OUT}/mesench_subcluster_immune.csv  (+ summary)\n[DONE]", flush=True)
