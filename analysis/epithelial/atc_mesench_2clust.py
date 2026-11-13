"""
ATC Mesenchymal_dediff cells (epi_v5) re-embedded on the SAME X_scVI (recompute neighbors
/UMAP on the subset), split into ~2 clusters. Dotplot + UMAPs of the IL13RA2 program vs
cadherin switch. Run: CPU, brownlab_cpu_env.
"""
import numpy as np, pandas as pd
import scanpy as sc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = "data/revisions/epithelial_scsn_scvi_v5"
FIG = f"{OUT}/figures"
GENES = ['IL13RA2', 'CDH2', 'CDH1', 'PLAUR', 'SERPINE2', 'SERPINE1', 'MMP1', 'MMP2', 'MMP10', 'MMP14']

a = sc.read_h5ad(f"{OUT}/epithelial_scsn_annotated2.h5ad")
sub = a[(a.obs['condition'].astype(str) == 'ATC') &
        (a.obs['epi_v5_annot'].astype(str) == 'Mesenchymal_dediff')].copy()
del a
print(f"[SUBSET] {sub.n_obs} ATC Mesenchymal_dediff cells; X_scVI present: {'X_scVI' in sub.obsm}", flush=True)

# re-embed on the SAME X_scVI (recompute graph/umap on the subset only)
sc.pp.neighbors(sub, use_rep='X_scVI', n_neighbors=15)
sc.tl.umap(sub)

# find leiden resolution giving exactly 2 clusters (fallback KMeans k=2)
CL = 'clust2'
chosen = None
for res in [0.05, 0.1, 0.15, 0.2, 0.3, 0.4]:
    sc.tl.leiden(sub, resolution=res, key_added=CL, flavor='igraph', n_iterations=-1)
    k = sub.obs[CL].nunique()
    print(f"  leiden res={res} -> {k} clusters", flush=True)
    if k == 2: chosen = res; break
if chosen is None:
    from sklearn.cluster import KMeans
    km = KMeans(n_clusters=2, n_init=10, random_state=0).fit(sub.obsm['X_scVI'])
    sub.obs[CL] = pd.Categorical(km.labels_.astype(str))
    print("  [fallback] KMeans k=2 on X_scVI", flush=True)
sub.obs[CL] = sub.obs[CL].astype('category')
print(f"[CLUSTERS] sizes: {sub.obs[CL].value_counts().to_dict()}", flush=True)

genes = [g for g in GENES if g in sub.var_names]
print(f"[GENES] {genes}", flush=True)
# per-cluster mean expression (to see which cluster is the IL13RA2/mesenchymal one)
mean_tbl = pd.DataFrame({g: sub[:, g].X.toarray().ravel() if hasattr(sub[:, g].X, 'toarray')
                         else np.asarray(sub[:, g].X).ravel() for g in genes})
mean_tbl[CL] = sub.obs[CL].values
print("[MEANS] per cluster:\n", mean_tbl.groupby(CL).mean().round(2).T.to_string(), flush=True)

# order clusters so the IL13RA2-high one is second (right)
order = list(mean_tbl.groupby(CL)['IL13RA2'].mean().sort_values().index)
sub.obs[CL] = sub.obs[CL].cat.reorder_categories(order)

sc.pl.dotplot(sub, genes, groupby=CL, standard_scale='var', show=False,
              title='ATC Mesenchymal_dediff — 2 clusters (X_scVI)')
plt.savefig(f"{FIG}/atc_mesench_2clust_dotplot.png", dpi=200, bbox_inches='tight')
plt.savefig(f"{FIG}/atc_mesench_2clust_dotplot.pdf", bbox_inches='tight'); plt.close()

fig, axes = plt.subplots(1, 4, figsize=(20, 4.6))
for ax, c in zip(axes, [CL, 'IL13RA2', 'CDH2', 'CDH1']):
    sc.pl.umap(sub, color=c, ax=ax, show=False, size=25,
               color_map='magma' if c != CL else None, legend_loc='on data' if c == CL else 'right margin')
plt.savefig(f"{FIG}/atc_mesench_2clust_umap.png", dpi=180, bbox_inches='tight'); plt.close()

sub.write_h5ad(f"{OUT}/atc_mesench_reembed.h5ad")
print(f"[SAVED] atc_mesench_2clust_dotplot.png, _umap.png, atc_mesench_reembed.h5ad\n[DONE]", flush=True)
