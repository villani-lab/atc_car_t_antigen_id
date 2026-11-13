"""
epi_v5 step 1b: recluster the immune-ENRICHED subclusters (7,10,19,26 from iter1)
at high resolution to isolate a pure immune pocket. Iterative 'go hard' pass.
"""
import os
import numpy as np, pandas as pd, scipy.sparse as sp
import scanpy as sc

REV = "data/revisions"
OUT = f"{REV}/epi_v5_build"
IMMUNE = ['PTPRC', 'CD84', 'CD68', 'CD3E', 'CD3D', 'IL32', 'CCL4', 'CCL3', 'RGS1', 'IL7R']
ENRICHED = ['7', '10', '19', '26']       # immune_score > ~0.25 from iter1
RES = 3.0

a = sc.read_h5ad(f"{REV}/epithelial_scsn_scvi_v4/epithelial_scsn_annotated2.h5ad")
md = a[a.obs['epi_v4_annot'].astype(str) == 'Mesenchymal_dediff'].copy(); del a
sub1 = pd.read_csv(f"{OUT}/mesench_subcluster_immune.csv", index_col=0)
md.obs['sub1'] = sub1['sub'].reindex(md.obs_names).astype(str).values
enr = md[md.obs['sub1'].isin(ENRICHED)].copy()
print(f"[SUBSET] immune-enriched (sub1 in {ENRICHED}): {enr.n_obs} cells", flush=True)

imm = [g for g in IMMUNE if g in enr.var_names]
sc.tl.score_genes(enr, imm, score_name='immune_score', use_raw=False)
sc.pp.neighbors(enr, use_rep='X_scVI', n_neighbors=15)
sc.tl.leiden(enr, resolution=RES, key_added='sub2', flavor='igraph', n_iterations=-1)
print(f"[CLUSTER] res={RES} -> {enr.obs['sub2'].nunique()} subclusters", flush=True)

Xi = enr[:, imm].X; Xi = Xi.toarray() if sp.issparse(Xi) else np.asarray(Xi)
det = pd.DataFrame(Xi > 0, columns=imm, index=enr.obs_names)
det['sub2'] = enr.obs['sub2'].values; det['immune_score'] = enr.obs['immune_score'].values
gb = det.groupby('sub2')
summ = pd.DataFrame({'n': gb.size(), 'immune_score': gb['immune_score'].mean()})
for m in imm: summ[f'{m}%'] = (gb[m].mean() * 100).round(0)
# co-expression: fraction of cells positive for >=3 of the immune markers (real immune cells)
det['n_pos'] = det[imm].sum(1)
summ['multi_pos%'] = (det.groupby('sub2').apply(lambda d: (d['n_pos'] >= 3).mean()) * 100).round(0)
summ = summ.sort_values('immune_score', ascending=False)
pd.set_option('display.width', 260, 'display.max_columns', 30)
print("\n=== iter2 per-subcluster immune metrics (multi_pos% = >=3 immune markers co-detected) ===", flush=True)
print(summ.round(3).to_string(), flush=True)
enr.obs[['sub1', 'sub2', 'immune_score']].to_csv(f"{OUT}/mesench_immune_iter2.csv")
print(f"\n[SAVED] {OUT}/mesench_immune_iter2.csv\n[DONE]", flush=True)
