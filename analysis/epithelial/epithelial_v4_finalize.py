"""
ATC/PTC revisions — epi v4 finalize before browser.

1) Attempt to cleave residual FN1 out of Thyrocyte_1: subcluster Thyrocyte_1 (X_scVI)
   into 2; reassign a subcluster to FN1 ONLY if it is genuinely FN1-high / TPO-low
   (FN1 mean >= 4.0 and TPO mean < 3.0). Otherwise keep Thyrocyte_1 whole
   ("doesn't resolve cleanly" -> proceed as is).
2) Remove the 'Other' cluster (old cluster 8, 11 cells).
3) Rename + renumber the final named clusters to unique integers (cellbrowser needs ints):
   1=Thyrocyte_1  2=Thyrocyte_2  3=Squamous_transdiff  4=Mesenchymal_dediff
   5=Mesenchymal_dediff_cycling   (S100A2_KRT17->Squamous_transdiff, FN1->Mesenchymal_dediff,
   Cycling->Mesenchymal_dediff_cycling)
   Integer stored in obs['cluster']; name kept in obs['epi_v4_annot'].

Outputs: epithelial_scsn_annotated2.h5ad, cluster legend CSV, refreshed UMAP + dotplot.
Run: CPU, brownlab_cpu_env.
"""
import os, sys
import numpy as np, pandas as pd
import scanpy as sc
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.append('.')
from functions.scRNAseq_processing import subcluster

OUT_DIR = "data/revisions/epithelial_scsn_scvi_v4"
IN_H5AD = os.path.join(OUT_DIR, "epithelial_scsn_annotated.h5ad")
OUT_H5AD = os.path.join(OUT_DIR, "epithelial_scsn_annotated2.h5ad")
FIG_DIR = os.path.join(OUT_DIR, "figures")
REP = "X_scVI"
MARKERS = ['TPO', 'TSHR', 'PAX8', 'TG', 'FN1', 'S100A2', 'KRT17', 'TOP2A', 'MKI67', 'EPCAM']
FN1_THR, TPO_THR = 4.0, 3.0   # a Thyrocyte_1 subcluster is FN1 contaminant if FN1>=4 and TPO<3

print(f"[LOAD] {IN_H5AD}", flush=True)
data = sc.read_h5ad(IN_H5AD)
MARKERS = [g for g in MARKERS if g in data.var_names]
CL = 'cleave'
data.obs[CL] = data.obs['epi_v4_annot'].astype(str)

def means(ids):
    out = {}
    for s in ids:
        m = (data.obs[CL] == s).values
        X = data[m, MARKERS].X
        X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
        out[s] = pd.Series(X.mean(0), index=MARKERS)
    df = pd.DataFrame(out).T
    print(df.round(2).to_string(), flush=True)
    return df

# -- 1) Cleave FN1 out of Thyrocyte_1 ------------------------------------------
print("\n[CLEAVE] subcluster Thyrocyte_1 -> 2", flush=True)
data = subcluster(data, 'Thyrocyte_1', CL, target_n=2, use_rep=REP, n_neighbors=30, start_res=0.2)
t1_ids = sorted([s for s in data.obs[CL].unique() if s.startswith('Thyrocyte_1_')])
mt = means(t1_ids)
contaminant = [s for s in t1_ids if mt.loc[s, 'FN1'] >= FN1_THR and mt.loc[s, 'TPO'] < TPO_THR]
if contaminant:
    print(f"[CLEAVE] FN1 contaminant subcluster(s) {contaminant} -> reassigned to FN1", flush=True)
    for s in contaminant:
        data.obs.loc[data.obs[CL] == s, CL] = 'FN1'
    for s in [x for x in t1_ids if x not in contaminant]:
        data.obs.loc[data.obs[CL] == s, CL] = 'Thyrocyte_1'
else:
    print("[CLEAVE] no clean FN1 subcluster (Thyrocyte_1 stays whole)", flush=True)
    data.obs.loc[data.obs[CL].str.startswith('Thyrocyte_1'), CL] = 'Thyrocyte_1'

# -- 2) Remove 'Other' ---------------------------------------------------------
n_other = int((data.obs[CL] == 'Other').sum())
data = data[data.obs[CL] != 'Other'].copy()
print(f"[REMOVE] dropped 'Other' ({n_other} cells) -> {data.n_obs} cells remain", flush=True)

# -- 3) Rename + renumber to integers ------------------------------------------
RENAME = {'Thyrocyte_1': 'Thyrocyte_1', 'Thyrocyte_2': 'Thyrocyte_2',
          'S100A2_KRT17': 'Squamous_transdiff', 'FN1': 'Mesenchymal_dediff',
          'Cycling': 'Mesenchymal_dediff_cycling'}
data.obs[CL] = data.obs[CL].map(RENAME)
NUM = {'Thyrocyte_1': 1, 'Thyrocyte_2': 2, 'Squamous_transdiff': 3,
       'Mesenchymal_dediff': 4, 'Mesenchymal_dediff_cycling': 5}
data.obs['epi_v4_annot'] = pd.Categorical(data.obs[CL], categories=[k for k in NUM if k in set(data.obs[CL])])
data.obs['cluster'] = data.obs['epi_v4_annot'].map(NUM).astype(int).astype(str)
data.obs['cluster'] = pd.Categorical(data.obs['cluster'],
                                     categories=[str(NUM[k]) for k in NUM if k in set(data.obs['epi_v4_annot'])])
legend = pd.DataFrame({'cluster': [NUM[k] for k in NUM if k in set(data.obs['epi_v4_annot'])],
                       'name':    [k for k in NUM if k in set(data.obs['epi_v4_annot'])]})
legend['n_cells'] = legend['name'].map(data.obs['epi_v4_annot'].value_counts())
legend.to_csv(os.path.join(OUT_DIR, "epi_v4_cluster_legend.csv"), index=False)
print("[LEGEND]\n" + legend.to_string(index=False), flush=True)

data.obs.drop(columns=[CL], inplace=True)
data.write_h5ad(OUT_H5AD)
print(f"[SAVED] {OUT_H5AD}", flush=True)

# -- Plots (labelled 'N: name') ------------------------------------------------
data.obs['cluster_lab'] = pd.Categorical(
    [f"{NUM[n]}: {n}" for n in data.obs['epi_v4_annot']],
    categories=[f"{NUM[k]}: {k}" for k in NUM if k in set(data.obs['epi_v4_annot'])])
order = list(data.obs['cluster_lab'].cat.categories)
sc.pl.umap(data, color='cluster_lab', legend_loc='right margin', size=3,
           title='epi v4 — final clusters', show=False)
plt.savefig(os.path.join(FIG_DIR, "epi_v4_final_umap.pdf"), bbox_inches='tight', dpi=300)
plt.savefig(os.path.join(FIG_DIR, "epi_v4_final_umap.png"), bbox_inches='tight', dpi=200)
plt.close()
sc.pl.dotplot(data, MARKERS, groupby='cluster_lab', categories_order=order,
              standard_scale='var', show=False)
plt.savefig(os.path.join(FIG_DIR, "epi_v4_final_dotplot.pdf"), bbox_inches='tight')
plt.savefig(os.path.join(FIG_DIR, "epi_v4_final_dotplot.png"), bbox_inches='tight', dpi=200)
plt.close()
print(f"[SAVED] final UMAP + dotplot in {FIG_DIR}\n[DONE]", flush=True)
