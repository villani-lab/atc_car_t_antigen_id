import numpy as np, pandas as pd, scanpy as sc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT="data/revisions/epithelial_scsn_scvi_v5"
FIG=f"{OUT}/figures"
GENES=['AGR2','KRT8','KRT18','KRT19','EPCAM','CDH1','TG','TSHR','IGFBP5','IGFBP7','NUPR1','VIM','CDH2','COL1A2','FN1','IL13RA2']
sub=sc.read_h5ad(f"{OUT}/atc_mesench_reembed.h5ad")
# merge clustN 1 and 3 -> '1' (matrix-secretory/quiescent merged); keep others
m=sub.obs['clustN'].astype(str).replace({'3':'1'})
sub.obs['clustM']=pd.Categorical(m)
print("[MERGE] clustM sizes:", sub.obs['clustM'].value_counts().to_dict(),flush=True)
CL='clustM'
# order by mean IL13RA2 desc
il=sub[:,'IL13RA2'].X; il=il.toarray().ravel() if hasattr(il,'toarray') else np.asarray(il).ravel()
order=list(pd.Series(il).groupby(sub.obs[CL].values).mean().sort_values(ascending=False).index)
sub.obs[CL]=sub.obs[CL].cat.reorder_categories(order)
genes=[g for g in GENES if g in sub.var_names]
mt=pd.DataFrame({g:(sub[:,g].X.toarray().ravel() if hasattr(sub[:,g].X,'toarray') else np.asarray(sub[:,g].X).ravel()) for g in genes}); mt[CL]=sub.obs[CL].values
print("[MEANS] merged clusters:\n", mt.groupby(CL).mean().round(2).T.to_string(),flush=True)
sc.pl.dotplot(sub,genes,groupby=CL,standard_scale='var',show=False,
              title='ATC Mesenchymal_dediff — clusters 1+3 merged (X_scVI)')
plt.savefig(f"{FIG}/atc_mesench_state_dotplot.png",dpi=200,bbox_inches='tight')
plt.savefig(f"{FIG}/atc_mesench_state_dotplot.pdf",bbox_inches='tight'); plt.close()
sub.write_h5ad(f"{OUT}/atc_mesench_reembed.h5ad")
print("[SAVED] atc_mesench_state_dotplot.png + updated object (clustM)\n[DONE]",flush=True)
