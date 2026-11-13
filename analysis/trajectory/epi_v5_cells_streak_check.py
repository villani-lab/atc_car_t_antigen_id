"""
R1 Comment 2 — what are the 62 ATC09 cells that form a disconnected streak at the top-left of the run-5 cell ForceAtlas2,
and why do they get their own pole? (user 2026-11-05)
Streak = cells left of every PTC cell on FA_1 (5_cells_noCCplus/forceatlas_projected_all_ptc/all_cells_fa_coordinates.csv).
1. Graph: kNN-15 graph of the seed-0 balanced cells on X_pca_harmony (as used for the layout): connected components, share of
   each streak cell's neighbours that are streak cells, nearest-neighbour distance to non-streak cells.
2. QC from layers['counts']: total counts, genes detected, % mitochondrial; streak vs other ATC09 cells vs all ATC.
3. obs columns of the epi_v5 object: categorical columns tabulated streak vs other ATC09.
4. Genes: Wilcoxon (scanpy rank_genes_groups) streak vs the other ATC09 cells on log-normalised counts; plus a fixed panel of
   lineage / contamination / stress markers.
Writes NEW folder .../forceatlas_projected_all_ptc/streak_ATC09/ (refuses if exists). Run: CPU, env atc_seacells.
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
import anndata as ad, scanpy as sc
from scipy.sparse.csgraph import connected_components
from sklearn.neighbors import NearestNeighbors

REV = "data/revisions"
RD = f"{REV}/palantir_metacell/5_cells_noCCplus"
FAD = f"{RD}/forceatlas_projected_all_ptc"
OUT = f"{FAD}/streak_ATC09"
if os.path.exists(OUT):
    sys.exit(f"[REFUSING] {OUT} exists")
os.makedirs(OUT)
REP = 'X_pca_harmony'
PANEL = ['EPCAM', 'KRT8', 'KRT18', 'KRT19', 'TG', 'PAX8', 'VIM', 'FN1', 'PTPRC', 'CD3E', 'CD68', 'LYZ', 'COL1A1', 'COL3A1', 'DCN',
         'ACTA2', 'PECAM1', 'VWF', 'HBB', 'HBA1', 'MKI67', 'TOP2A', 'HSPA1A', 'HSPA1B', 'FOS', 'JUN', 'MALAT1', 'NEAT1', 'IL13RA2',
         'ISG15', 'IFI27', 'MT2A', 'XIST']

t = pd.read_csv(f"{FAD}/all_cells_fa_coordinates.csv", index_col=0)
thr = t.loc[t['condition'] == 'PTC', 'FA_1'].min()
streak = t.index[t['FA_1'] < thr]
print(f"[STREAK] {len(streak)} cells: {t.loc[streak, 'sample'].value_counts().to_dict()} | states "
      f"{t.loc[streak, 'epi_v5_annot'].value_counts().to_dict()}", flush=True)

# ---- 1. graph connectivity in the balanced set
S = ad.read_h5ad(f"{RD}/state_space/cell_space.h5ad")
s0 = pd.read_csv(f"{RD}/balanced_cells_patient_test/seed0_cells.csv", index_col=0)
b = ad.AnnData(obs=S.obs.loc[s0.index].copy(), obsm={REP: np.asarray(S[s0.index].obsm[REP])})
sc.pp.neighbors(b, use_rep=REP, n_neighbors=15, random_state=0)
ncomp, lab = connected_components(b.obsp['connectivities'], directed=False)
comp = pd.Series(lab, index=b.obs_names)
sizes = comp.value_counts()
print(f"[GRAPH] kNN-15 graph of {b.n_obs} balanced cells: {ncomp} connected components, sizes {sizes.head(6).to_dict()}", flush=True)
print(f"[GRAPH] streak cells by component: {comp.reindex(streak).value_counts().to_dict()}", flush=True)
Zb = np.asarray(b.obsm[REP]); isst = b.obs_names.isin(streak)
_, nb = NearestNeighbors(n_neighbors=16).fit(Zb).kneighbors(Zb[isst])
frac_st = isst[nb[:, 1:]].mean(1)
d_out = NearestNeighbors(n_neighbors=1).fit(Zb[~isst]).kneighbors(Zb[isst])[0][:, 0]
d_in = NearestNeighbors(n_neighbors=2).fit(Zb[~isst]).kneighbors(Zb[~isst])[0][:, 1]
print(f"[GRAPH] share of each streak cell's 15 neighbours that are streak cells: median {np.median(frac_st):.2f} "
      f"(min {frac_st.min():.2f}) | distance to nearest non-streak cell: median {np.median(d_out):.1f} vs typical "
      f"nearest-neighbour distance among other cells {np.median(d_in):.1f}", flush=True)

# ---- 2-4. expression, QC, obs
A = ad.read_h5ad(f"{REV}/epithelial_scsn_scvi_v5/epithelial_scsn_annotated2.h5ad")
atc = A.obs_names[A.obs['condition'].astype(str) == 'ATC']
atc = atc[atc.isin(t.index)]
X = A[atc].copy(); del A
C = X.layers['counts']; C = C if sp.issparse(C) else sp.csr_matrix(C)
grp = np.where(X.obs_names.isin(streak), 'streak', np.where(X.obs['sample'].astype(str) == 'ATC09', 'ATC09_other', 'ATC_other'))
X.obs['grp'] = pd.Categorical(grp)
mt = X.var_names.str.startswith('MT-')
qc = pd.DataFrame({'grp': grp, 'total_counts': np.asarray(C.sum(1)).ravel(),
                   'n_genes': np.asarray((C > 0).sum(1)).ravel(),
                   'pct_mt': 100 * np.asarray(C[:, mt].sum(1)).ravel() / np.maximum(np.asarray(C.sum(1)).ravel(), 1)},
                  index=X.obs_names)
qs = qc.groupby('grp')[['total_counts', 'n_genes', 'pct_mt']].median().round(1)
qs['n_cells'] = qc['grp'].value_counts()
qs.to_csv(f"{OUT}/qc_summary.csv"); qc.to_csv(f"{OUT}/qc_per_cell.csv")
print("[QC] medians:\n", qs.to_string(), flush=True)

cat_cols = [c for c in X.obs.columns if (X.obs[c].dtype.name in ('category', 'object', 'bool')) and X.obs[c].nunique() <= 60
            and c not in ('grp',)]
a9 = X.obs[X.obs['sample'].astype(str) == 'ATC09']
lines = []
for c in cat_cols:
    ct = pd.crosstab(a9[c].astype(str), a9['grp'].astype(str))
    if ct.shape[0] > 1:
        lines.append(f"--- {c}\n{ct.to_string()}")
open(f"{OUT}/obs_columns_streak_vs_ATC09.txt", 'w').write("\n".join(lines) + "\n")
print(f"[OBS] categorical columns tabulated (ATC09 only) -> obs_columns_streak_vs_ATC09.txt; numeric obs medians:", flush=True)
num_cols = [c for c in X.obs.columns if pd.api.types.is_numeric_dtype(X.obs[c]) and not pd.api.types.is_bool_dtype(X.obs[c])]
if num_cols:
    print(a9.groupby('grp', observed=True)[num_cols].median().T.round(3).to_string(), flush=True)
for blk in lines[:12]:
    print(blk, flush=True)

X.raw = None; X.X = C.astype(np.float32).copy(); sc.pp.normalize_total(X, target_sum=1e4); sc.pp.log1p(X)
X.var = pd.DataFrame(index=X.var_names)
a9x = X[X.obs['sample'].astype(str) == 'ATC09'].copy()
a9x.raw = None                                  # epi_v5 object carries .raw; test the normalised log values instead
sc.tl.rank_genes_groups(a9x, 'grp', groups=['streak'], reference='ATC09_other', method='wilcoxon', pts=True, use_raw=False)
de = sc.get.rank_genes_groups_df(a9x, group='streak')
de = de[de['pct_nz_group'] >= 0.2].sort_values('logfoldchanges', ascending=False)
de.to_csv(f"{OUT}/de_streak_vs_other_ATC09.csv", index=False)
up = de[(de['pvals_adj'] < 0.05) & (de['logfoldchanges'] > 1)].head(40)
dn = de[(de['pvals_adj'] < 0.05) & (de['logfoldchanges'] < -1)].sort_values('logfoldchanges').head(20)
print(f"\n[DE] streak vs other ATC09 cells: {int(((de['pvals_adj'] < 0.05) & (de['logfoldchanges'] > 1)).sum())} up, "
      f"{int(((de['pvals_adj'] < 0.05) & (de['logfoldchanges'] < -1)).sum())} down (padj<0.05, |log2FC|>1, >=20% of streak cells)",
      flush=True)
print("[DE] top up:\n", up[['names', 'logfoldchanges', 'pct_nz_group', 'pvals_adj']].round(3).to_string(index=False),
      flush=True)
print("[DE] top down:\n", dn[['names', 'logfoldchanges', 'pct_nz_group', 'pvals_adj']].round(3).to_string(index=False),
      flush=True)
pan = [g for g in PANEL if g in X.var_names]
E = pd.DataFrame(X[:, pan].X.toarray() if sp.issparse(X[:, pan].X) else X[:, pan].X, index=X.obs_names, columns=pan)
pm = pd.concat({'mean_lognorm': E.groupby(grp).mean(), 'pct_detected': (E > 0).groupby(grp).mean() * 100}, axis=1).T.round(2)
pm.to_csv(f"{OUT}/marker_panel.csv")
print("\n[PANEL] marker panel (mean log-norm / % detected) by group:\n", pm.to_string(), flush=True)
print(f"[SAVED] {OUT}\n[DONE]", flush=True)
