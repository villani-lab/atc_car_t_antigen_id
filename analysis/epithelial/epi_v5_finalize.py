"""
epi_v5 finalize: renumber the 5 named populations to integer cluster ids (cellbrowser
needs ints), keep names in obs['epi_v5_annot']. No 'Other', no extra cleave — the
TSHR-vs-FN1 split already cleaves thyrocytes from FN1.
  1=Thyrocytes 2=Mesenchymal_dediff 3=Mesenchymal_dediff_cycling
  4=Squamous_transdiff 5=ISG_high
Outputs: epithelial_scsn_annotated2.h5ad, legend CSV, final UMAP + dotplot.
CPU, brownlab_cpu_env.
"""
import os
import pandas as pd
import scanpy as sc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT_DIR  = "data/revisions/epithelial_scsn_scvi_v5"
IN_H5AD  = os.path.join(OUT_DIR, "epithelial_scsn_annotated.h5ad")
OUT_H5AD = os.path.join(OUT_DIR, "epithelial_scsn_annotated2.h5ad")
FIG_DIR  = os.path.join(OUT_DIR, "figures")
MARKERS  = ['TSHR', 'TPO', 'PAX8', 'TG', 'FN1', 'VIM', 'IFI27', 'ISG15', 'SLPI',
            'KRT17', 'S100A2', 'MKI67', 'TOP2A', 'EPCAM']

NUM = {'Thyrocytes': 1, 'Mesenchymal_dediff': 2, 'Mesenchymal_dediff_cycling': 3,
       'Squamous_transdiff': 4, 'ISG_high': 5}

print(f"[LOAD] {IN_H5AD}", flush=True)
data = sc.read_h5ad(IN_H5AD)
MARKERS = [g for g in MARKERS if g in data.var_names]

present = [k for k in NUM if k in set(data.obs['epi_v5_annot'].astype(str))]
data.obs['epi_v5_annot'] = pd.Categorical(data.obs['epi_v5_annot'].astype(str), categories=present)
data.obs['cluster'] = pd.Categorical(data.obs['epi_v5_annot'].map(NUM).astype(int).astype(str),
                                     categories=[str(NUM[k]) for k in present])

legend = pd.DataFrame({'cluster': [NUM[k] for k in present], 'name': present})
legend['n_cells'] = legend['name'].map(data.obs['epi_v5_annot'].value_counts())
legend.to_csv(os.path.join(OUT_DIR, "epi_v5_cluster_legend.csv"), index=False)
print("[LEGEND]\n" + legend.to_string(index=False), flush=True)

data.write_h5ad(OUT_H5AD)
print(f"[SAVED] {OUT_H5AD}", flush=True)

data.obs['cluster_lab'] = pd.Categorical(
    [f"{NUM[n]}: {n}" for n in data.obs['epi_v5_annot']],
    categories=[f"{NUM[k]}: {k}" for k in present])
order = list(data.obs['cluster_lab'].cat.categories)
sc.pl.umap(data, color='cluster_lab', legend_loc='right margin', size=3,
           title='epi v5 — final annotated clusters', show=False)
plt.savefig(os.path.join(FIG_DIR, "epi_v5_final_umap.png"), bbox_inches='tight', dpi=200); plt.close()
sc.pl.dotplot(data, MARKERS, groupby='cluster_lab', categories_order=order,
              standard_scale='var', show=False)
plt.savefig(os.path.join(FIG_DIR, "epi_v5_final_dotplot.png"), bbox_inches='tight', dpi=200); plt.close()
print(f"[SAVED] final UMAP + dotplot in {FIG_DIR}\n[DONE]", flush=True)
