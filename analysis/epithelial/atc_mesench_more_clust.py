import numpy as np, pandas as pd, scanpy as sc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT="data/revisions/epithelial_scsn_scvi_v5"
FIG=f"{OUT}/figures"
PANEL=['IL13RA2','CDH2','CDH1','PLAUR','SERPINE2','SERPINE1','TGFB1','MMP1','MMP2','MMP10','MMP14']
DISCRIM=['MKI67','TOP2A','HSP90B1','PDIA4','ISG15','IFI6','SLC16A3','ADM','TFPI2','HLA-A']  # to tell IL13RA2 clusters apart
sub=sc.read_h5ad(f"{OUT}/atc_mesench_reembed.h5ad")
CL='clustN'
# resolution search -> aim for ~5-7 clusters
for res in [0.3,0.4,0.5,0.6,0.8,1.0]:
    sc.tl.leiden(sub,resolution=res,key_added=CL,flavor='igraph',n_iterations=-1)
    k=sub.obs[CL].nunique(); print(f"  leiden res={res} -> {k} clusters",flush=True)
    if k>=5: break
genes=[g for g in PANEL+DISCRIM if g in sub.var_names]
mt=pd.DataFrame({g:(sub[:,g].X.toarray().ravel() if hasattr(sub[:,g].X,'toarray') else np.asarray(sub[:,g].X).ravel()) for g in genes})
mt[CL]=sub.obs[CL].values
means=mt.groupby(CL).mean()
print(f"[CLUSTERS] n={sub.obs[CL].nunique()} sizes: {sub.obs[CL].value_counts().to_dict()}",flush=True)
print("[MEANS] per cluster (IL13RA2 first):\n", means[['IL13RA2']+[g for g in genes if g!='IL13RA2']].round(2).T.to_string(),flush=True)
# order clusters by IL13RA2 desc
order=list(means['IL13RA2'].sort_values(ascending=False).index)
sub.obs[CL]=sub.obs[CL].cat.reorder_categories(order)
sc.pl.dotplot(sub,[g for g in PANEL if g in sub.var_names],groupby=CL,standard_scale='var',show=False,
              title=f'ATC Mesenchymal_dediff — {sub.obs[CL].nunique()} clusters (X_scVI)  [panel]')
plt.savefig(f"{FIG}/atc_mesench_Nclust_panel.png",dpi=200,bbox_inches='tight'); plt.close()
sc.pl.dotplot(sub,[g for g in DISCRIM if g in sub.var_names],groupby=CL,standard_scale='var',show=False,
              title='discriminators (cycling / ER / IFN / hypoxia / invasion)')
plt.savefig(f"{FIG}/atc_mesench_Nclust_discrim.png",dpi=200,bbox_inches='tight'); plt.close()
fig,axes=plt.subplots(1,3,figsize=(16,4.6))
for ax,c in zip(axes,[CL,'IL13RA2','CDH2']):
    sc.pl.umap(sub,color=c,ax=ax,show=False,size=25,color_map='magma' if c!=CL else None,legend_loc='on data' if c==CL else 'right margin')
plt.savefig(f"{FIG}/atc_mesench_Nclust_umap.png",dpi=180,bbox_inches='tight'); plt.close()
sub.write_h5ad(f"{OUT}/atc_mesench_reembed.h5ad")
print("[SAVED] atc_mesench_Nclust_panel.png,_discrim.png,_umap.png\n[DONE]",flush=True)
