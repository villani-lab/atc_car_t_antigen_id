"""
epi_v5 annotation (from leiden_scvi_0.5, 7 clusters 0-6). User's split plan:
  6            -> Thyrocytes
  0, 3         -> subcluster; split by TSHR (Thyrocytes) vs FN1 (Mesenchymal_dediff)
  4            -> subcluster; ISG-high (IFI27/ISG15/SLPI) -> ISG_high;
                  KRT17/S100A2-high -> Squamous_transdiff; rest -> Mesenchymal_dediff
  2            -> subcluster; cycling (MKI67/TOP2A) -> Mesenchymal_dediff_cycling;
                  KRT17/S100A2-high -> Squamous_transdiff; FN1 -> Mesenchymal_dediff
  1, 5         -> Mesenchymal_dediff (core FN1+)
Diagnostic-first: prints whole-cluster + subcluster marker means, applies PROVISIONAL
threshold rules, writes annotated h5ad (with cluster_work so finalize can reuse the
exact subclustering) + UMAP + dotplot. CPU, brownlab_cpu_env.
"""
import os, sys
import numpy as np, pandas as pd
import scanpy as sc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

sys.path.append('.')
from functions.scRNAseq_processing import subcluster

OUT_DIR  = "data/revisions/epithelial_scsn_scvi_v5"
IN_H5AD  = os.path.join(OUT_DIR, "epithelial_scsn_integrated.h5ad")
OUT_H5AD = os.path.join(OUT_DIR, "epithelial_scsn_annotated.h5ad")
FIG_DIR  = os.path.join(OUT_DIR, "figures"); os.makedirs(FIG_DIR, exist_ok=True)

SRC_COL, WORK, REP = "leiden_scvi_0.5", "cluster_work", "X_scVI"
THYRO = ['TSHR', 'TPO', 'PAX8', 'TG']
ISG   = ['IFI27', 'ISG15', 'SLPI']
SQUAM = ['KRT17', 'S100A2']
CYCLE = ['MKI67', 'TOP2A']
MARKERS = THYRO + ['FN1'] + ISG + SQUAM + CYCLE + ['EPCAM', 'VIM']
# provisional thresholds (log-normalized mean expression); printed values let us tune
SQ_THR, ISG_THR, CYC_THR = 1.0, 1.0, 0.75
SPLITS = {'0': 3, '3': 3, '4': 4, '2': 4}

print(f"[LOAD] {IN_H5AD}", flush=True)
data = sc.read_h5ad(IN_H5AD)
data.obs[WORK] = data.obs[SRC_COL].astype(str)
MARKERS = [g for g in MARKERS if g in data.var_names]
missing = [g for g in (THYRO+['FN1']+ISG+SQUAM+CYCLE) if g not in data.var_names]
print(f"[MARKERS] present={MARKERS}\n[MARKERS] MISSING={missing}", flush=True)

def gmean(mask, genes):
    genes = [g for g in genes if g in data.var_names]
    X = data[mask, genes].X; X = X.toarray() if hasattr(X, 'toarray') else np.asarray(X)
    return float(X.mean()) if X.size else np.nan

# -- whole-cluster means (sanity: confirm 6=thyrocyte, 1/5=FN1, etc.) --
print("\n=== whole-cluster mean expression (leiden_scvi_0.5) ===", flush=True)
rows = {}
for c in sorted(data.obs[SRC_COL].astype(str).unique(), key=int):
    m = (data.obs[SRC_COL].astype(str) == c).values
    rows[c] = {'n': int(m.sum()), 'TSHR': gmean(m, ['TSHR']), 'FN1': gmean(m, ['FN1']),
               'thyro': gmean(m, THYRO), 'ISG': gmean(m, ISG), 'squam': gmean(m, SQUAM),
               'cycle': gmean(m, CYCLE)}
print(pd.DataFrame(rows).T.round(2).to_string(), flush=True)

# -- Splits --
for c, n in SPLITS.items():
    print(f"\n[SPLIT] cluster {c} -> {n}", flush=True)
    data = subcluster(data, c, WORK, target_n=n, use_rep=REP, n_neighbors=30, start_res=0.2)

def sub_table(prefix):
    ids = sorted([s for s in data.obs[WORK].unique() if s.startswith(prefix + '_')])
    rows = {}
    for s in ids:
        m = (data.obs[WORK] == s).values
        rows[s] = {'n': int(m.sum()), 'TSHR': gmean(m, ['TSHR']), 'FN1': gmean(m, ['FN1']),
                   'ISG': gmean(m, ISG), 'squam': gmean(m, SQUAM), 'cycle': gmean(m, CYCLE)}
    df = pd.DataFrame(rows).T
    print(f"\n[SUBMEANS] cluster {prefix}:\n{df.round(2).to_string()}", flush=True)
    return ids, df

group = {'6': 'Thyrocytes', '1': 'Mesenchymal_dediff', '5': 'Mesenchymal_dediff'}

# clusters 0 & 3: TSHR vs FN1
for c in ['0', '3']:
    ids, df = sub_table(c)
    for s in ids:
        group[s] = 'Thyrocytes' if df.loc[s, 'TSHR'] > df.loc[s, 'FN1'] else 'Mesenchymal_dediff'
    print(f"[ID] cluster{c} -> " + ", ".join(f"{s}:{group[s]}" for s in ids), flush=True)

# cluster 4: ISG / squamous / rest
ids4, df4 = sub_table('4')
for s in ids4:
    if df4.loc[s, 'squam'] >= SQ_THR:  group[s] = 'Squamous_transdiff'
    elif df4.loc[s, 'ISG'] >= ISG_THR: group[s] = 'ISG_high'
    else:                              group[s] = 'Mesenchymal_dediff'
print(f"[ID] cluster4 -> " + ", ".join(f"{s}:{group[s]}" for s in ids4), flush=True)

# cluster 2: cycling / squamous / FN1
ids2, df2 = sub_table('2')
for s in ids2:
    if df2.loc[s, 'cycle'] >= CYC_THR:  group[s] = 'Mesenchymal_dediff_cycling'
    elif df2.loc[s, 'squam'] >= SQ_THR: group[s] = 'Squamous_transdiff'
    else:                               group[s] = 'Mesenchymal_dediff'
print(f"[ID] cluster2 -> " + ", ".join(f"{s}:{group[s]}" for s in ids2), flush=True)

# -- build annotation --
lab = data.obs[WORK].astype(str).map(group)
if lab.isna().any():
    miss = sorted(data.obs.loc[lab.isna(), WORK].astype(str).unique())
    print(f"[WARN] unmapped -> Mesenchymal_dediff: {miss}", flush=True); lab = lab.fillna('Mesenchymal_dediff')
order = [c for c in ['Thyrocytes', 'Mesenchymal_dediff', 'Mesenchymal_dediff_cycling',
                     'Squamous_transdiff', 'ISG_high'] if c in set(lab)]
data.obs['epi_v5_annot'] = pd.Categorical(lab, categories=order)
print("\n[ANNOT] final sizes:\n", data.obs['epi_v5_annot'].value_counts().to_string(), flush=True)
print("\n[ANNOT] by condition:\n",
      pd.crosstab(data.obs['epi_v5_annot'], data.obs['condition']).to_string(), flush=True)

data.obs[['epi_v5_annot', WORK, SRC_COL]].to_csv(os.path.join(OUT_DIR, "epi_v5_annotation.csv"))
data.write_h5ad(OUT_H5AD)
print(f"[SAVED] {OUT_H5AD}", flush=True)

sc.pl.umap(data, color='epi_v5_annot', legend_loc='right margin', size=3,
           title='epi v5 — annotation', show=False)
plt.savefig(os.path.join(FIG_DIR, "epi_v5_annot_umap.png"), bbox_inches='tight', dpi=200); plt.close()
DP = [g for g in ['TSHR','TPO','PAX8','TG','FN1','VIM','IFI27','ISG15','SLPI','KRT17','S100A2','MKI67','TOP2A','EPCAM'] if g in data.var_names]
sc.pl.dotplot(data, DP, groupby='epi_v5_annot', categories_order=order, standard_scale='var', show=False)
plt.savefig(os.path.join(FIG_DIR, "epi_v5_annot_dotplot.png"), bbox_inches='tight', dpi=200); plt.close()
print(f"[SAVED] UMAP + dotplot in {FIG_DIR}\n[DONE]", flush=True)
