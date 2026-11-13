"""
ATC/PTC revisions — epi v4 manual cluster surgery (from leiden_scvi_0.5, 9 clusters).

Splits (functions.scRNAseq_processing.subcluster, on X_scVI):
  cluster 0 -> 5 subclusters (finer, to isolate any real S100A2/KRT17 pocket)
  cluster 4 -> 2 subclusters
  cluster 3 -> 2 subclusters (leiden may give 3)

Identity by THRESHOLD on mean normalized expression (not just argmax), so a
subcluster is only called S100A2/KRT17 or Thyrocyte if it truly clears the bar:
  TPO   >= 3.0 -> thyrocyte-like  (goes to Thyrocyte_1)
  S100A2>= 3.0 -> genuine S100A2/KRT17
  cycling (TOP2A+MKI67 argmax within cluster 3) -> Cycling
  everything else -> FN1

Final annotation 'epi_v4_annot':
  Thyrocyte_1  = cluster 6 + all TPO-high subs of 0 and 4
  Thyrocyte_2  = cluster 7
  S100A2_KRT17 = every subcluster (from 0 or 3) with S100A2 >= 3.0
  Cycling      = cluster 3 cycling sub
  FN1          = 1,2,5 + all remaining subs of 0/3/4  (incl. 3_2 per user)
  Other        = cluster 8 (11 cells)

Outputs: annotated h5ad, obs CSV, UMAP + marker dotplot. Run: CPU, brownlab_cpu_env.
"""
import os, sys
import numpy as np, pandas as pd
import scanpy as sc
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.append('.')
from functions.scRNAseq_processing import subcluster

OUT_DIR = "data/revisions/epithelial_scsn_scvi_v4"
IN_H5AD = os.path.join(OUT_DIR, "epithelial_scsn_integrated.h5ad")
OUT_H5AD = os.path.join(OUT_DIR, "epithelial_scsn_annotated.h5ad")
FIG_DIR = os.path.join(OUT_DIR, "figures"); os.makedirs(FIG_DIR, exist_ok=True)

SRC_COL, WORK, REP = "leiden_scvi_0.5", "cluster_work", "X_scVI"
MARKERS = ['TPO', 'TSHR', 'PAX8', 'TG', 'FN1', 'S100A2', 'KRT17', 'TOP2A', 'MKI67', 'EPCAM']
TPO_THR, S100_THR = 3.0, 3.0
SPLITS = {'0': 5, '4': 2, '3': 2}

print(f"[LOAD] {IN_H5AD}", flush=True)
data = sc.read_h5ad(IN_H5AD)
data.obs[WORK] = data.obs[SRC_COL].astype(str)
MARKERS = [g for g in MARKERS if g in data.var_names]

def sub_means(prefix):
    ids = sorted([s for s in data.obs[WORK].unique() if s.startswith(prefix + '_')])
    out = {}
    for s in ids:
        m = (data.obs[WORK] == s).values
        X = data[m, MARKERS].X
        X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
        out[s] = pd.Series(X.mean(0), index=MARKERS)
    df = pd.DataFrame(out).T
    print(f"[MEANS] cluster {prefix} subclusters:\n{df.round(2).to_string()}", flush=True)
    return ids, df

# -- Splits --------------------------------------------------------------------
for c, n in SPLITS.items():
    print(f"\n[SPLIT] cluster {c} -> {n}", flush=True)
    data = subcluster(data, c, WORK, target_n=n, use_rep=REP, n_neighbors=30, start_res=0.2)

# -- Threshold-based identity assignment ---------------------------------------
group = {'6': 'Thyrocyte_1', '7': 'Thyrocyte_2', '8': 'Other', '1': 'FN1', '2': 'FN1', '5': 'FN1'}

ids0, m0 = sub_means('0')
for s in ids0:
    if m0.loc[s, 'TPO'] >= TPO_THR:        group[s] = 'Thyrocyte_1'
    elif m0.loc[s, 'S100A2'] >= S100_THR:  group[s] = 'S100A2_KRT17'
    else:                                  group[s] = 'FN1'
print(f"[ID] cluster0 -> " + ", ".join(f"{s}:{group[s]}(TPO{m0.loc[s,'TPO']:.1f},S100{m0.loc[s,'S100A2']:.1f})" for s in ids0), flush=True)

ids4, m4 = sub_means('4')
for s in ids4:
    group[s] = 'Thyrocyte_1' if m4.loc[s, 'TPO'] >= TPO_THR else 'FN1'
print(f"[ID] cluster4 -> " + ", ".join(f"{s}:{group[s]}" for s in ids4), flush=True)

ids3, m3 = sub_means('3')
cyc3 = (m3[['TOP2A', 'MKI67']].sum(1)).idxmax()
for s in ids3:
    if s == cyc3:                          group[s] = 'Cycling'
    elif m3.loc[s, 'S100A2'] >= S100_THR:  group[s] = 'S100A2_KRT17'
    else:                                  group[s] = 'FN1'
print(f"[ID] cluster3 -> " + ", ".join(f"{s}:{group[s]}(S100{m3.loc[s,'S100A2']:.1f})" for s in ids3), flush=True)

# -- Build annotation ----------------------------------------------------------
lab = data.obs[WORK].astype(str).map(group)
if lab.isna().any():
    miss = sorted(data.obs.loc[lab.isna(), WORK].astype(str).unique())
    print(f"[WARN] unmapped -> FN1: {miss}", flush=True); lab = lab.fillna('FN1')
order = [c for c in ['Thyrocyte_1', 'Thyrocyte_2', 'S100A2_KRT17', 'Cycling', 'FN1', 'Other'] if c in set(lab)]
data.obs['epi_v4_annot'] = pd.Categorical(lab, categories=order)
print("\n[ANNOT] final sizes:\n", data.obs['epi_v4_annot'].value_counts().to_string(), flush=True)
n_s100 = (data.obs['epi_v4_annot'] == 'S100A2_KRT17').sum()
print(f"[ANNOT] S100A2_KRT17 = {n_s100} cells "
      f"(cluster-0 pockets clearing S100>= {S100_THR}: {[s for s in ids0 if group[s]=='S100A2_KRT17']})", flush=True)

# -- Save + plots --------------------------------------------------------------
data.obs[['epi_v4_annot', WORK, SRC_COL]].to_csv(os.path.join(OUT_DIR, "epi_v4_annotation.csv"))
data.write_h5ad(OUT_H5AD)
print(f"[SAVED] {OUT_H5AD}", flush=True)

sc.pl.umap(data, color='epi_v4_annot', legend_loc='right margin', size=3,
           title='epi v4 — new clusters', show=False)
plt.savefig(os.path.join(FIG_DIR, "epi_v4_new_clusters_umap.pdf"), bbox_inches='tight', dpi=300)
plt.savefig(os.path.join(FIG_DIR, "epi_v4_new_clusters_umap.png"), bbox_inches='tight', dpi=200)
plt.close()

sc.pl.dotplot(data, MARKERS, groupby='epi_v4_annot', categories_order=order,
              standard_scale='var', show=False)
plt.savefig(os.path.join(FIG_DIR, "epi_v4_new_clusters_dotplot.pdf"), bbox_inches='tight')
plt.savefig(os.path.join(FIG_DIR, "epi_v4_new_clusters_dotplot.png"), bbox_inches='tight', dpi=200)
plt.close()
print(f"[SAVED] UMAP + dotplot in {FIG_DIR}\n[DONE]", flush=True)
