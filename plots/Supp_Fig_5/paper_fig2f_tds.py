"""Fig 2F restructured like 2G: clusters on y (named), features on x.
First column = TDS score (own diverging legend, per-cluster mean); rest = lineage/EMT genes
(norm expr, shared scale, avg over all cells). Black borders, flipped, compressed."""
import numpy as np, scipy.sparse as sp
import scanpy as sc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import matplotlib.colors as mc
from matplotlib.lines import Line2D
matplotlib.rcParams['pdf.fonttype'] = 42   # editable text in Illustrator (not per-glyph paths)
matplotlib.rcParams['ps.fonttype'] = 42

V5  = "data/revisions/epithelial_scsn_scvi_v5"
FIG = f"{V5}/figures/paper"
TDS_GENES = ['DIO1','DIO2','DUOX1','DUOX2','FOXE1','GLIS3','NKX2-1','PAX8','SLC26A4','SLC5A5','SLC5A8','TG','THRA','THRB','TPO','TSHR']
GENES = ['IL13RA2','CD70','TMEM158','FZD1','CD163L1','EPCAM','CDH1','TG','TSHR','TPO','FN1','VIM','CDH2','IGFBP5','IGFBP7','NUPR1','AGR2','KRT8','KRT18','KRT19']
WOR = mc.LinearSegmentedColormap.from_list('wor', ['#ffffff','#febd68','#9d0208'])
DIV = mc.LinearSegmentedColormap.from_list('div', ['#053061','#ffffff','#67001f'])
CLord = ['5','4','2','1','0']
CNAME = {'5':'IL13RA2+ cluster 1','4':'IL13RA2+ cluster 2','2':'Dedifferentiated','1':'matrix-secretory/quiescent','0':'Epithelial retained'}

re = sc.read_h5ad(f"{V5}/atc_mesench_reembed.h5ad")
sc.tl.score_genes(re, [g for g in TDS_GENES if g in re.var_names], score_name='TDS_sc', use_raw=False)
cl = re.obs['clustM'].astype(str).values
def vec(g):
    x = re[:, g].X; return np.asarray(x.todense()).ravel() if sp.issparse(x) else np.asarray(x).ravel()
genes = [g for g in GENES if g in re.var_names]

G_avg = np.zeros((len(CLord), len(genes))); G_pct = np.zeros_like(G_avg)
T_mean = np.zeros(len(CLord)); T_pct = np.zeros(len(CLord))
for i, c in enumerate(CLord):
    m = cl == c; td = re.obs['TDS_sc'].values[m]
    T_mean[i] = td.mean(); T_pct[i] = (td > 0).mean() * 100
    for j, g in enumerate(genes):
        v = vec(g)[m]; G_pct[i, j] = (v > 0).mean() * 100; G_avg[i, j] = v.mean()
gmax = G_avg.max(); tmax = np.abs(T_mean).max()

SFULL = 100*2.2+6   # every cell has a TDS score -> score dot drawn at full size, color = mean score
cols = ['TDS'] + genes
fig, ax = plt.subplots(figsize=(0.46*len(cols)+2.4, 0.42*len(CLord)+1.2))
for i, c in enumerate(CLord):
    yy = len(CLord)-1-i
    ax.scatter(0, yy, s=SFULL, c=[DIV((T_mean[i]/tmax+1)/2)], edgecolors='black', linewidths=0.5)
    for j, g in enumerate(genes):
        ax.scatter(j+1, yy, s=G_pct[i,j]*2.2+6, c=[WOR(G_avg[i,j]/gmax if gmax>0 else 0)], edgecolors='black', linewidths=0.5)
ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=45, ha='right', fontsize=9)
ax.set_yticks(range(len(CLord))); ax.set_yticklabels([CNAME[c] for c in CLord[::-1]], fontsize=9)
ax.set_xlim(-0.6, len(cols)-0.4); ax.set_ylim(-0.6, len(CLord)-0.4)
ax.axvline(0.5, color='grey', lw=0.6, ls='--')
sm1 = plt.cm.ScalarMappable(cmap=WOR, norm=mc.Normalize(0, gmax)); sm1.set_array([])
cb1 = fig.colorbar(sm1, ax=ax, shrink=0.45, pad=0.02, location='right'); cb1.set_label('norm. expr (genes)', fontsize=8)
sm2 = plt.cm.ScalarMappable(cmap=DIV, norm=mc.Normalize(-tmax, tmax)); sm2.set_array([])
cb2 = fig.colorbar(sm2, ax=ax, shrink=0.45, pad=0.10, location='right'); cb2.set_label('TDS score', fontsize=8)
size_handles = [Line2D([0],[0], marker='o', ls='', markerfacecolor='lightgrey', markeredgecolor='black',
                       markersize=np.sqrt(p*2.2+6), label=f'{p}%') for p in [25,50,75,100]]
fig.legend(handles=size_handles, title='% expressing (genes)', loc='upper center',
           bbox_to_anchor=(0.45,-0.02), ncol=4, frameon=False, fontsize=8, title_fontsize=8,
           columnspacing=1.8, handletextpad=0.6)
ax.set_title('Fig 2f: TDS + lineage/EMT markers', fontsize=10)
fig.tight_layout()
fig.savefig(f"{FIG}/Fig2F_new_atc_dotplot.pdf", bbox_inches='tight')
fig.savefig(f"{FIG}/Fig2F_new_atc_dotplot.png", dpi=200, bbox_inches='tight'); plt.close()
print(f"[2F] TDS per cluster:", {CNAME[c]: round(float(T_mean[i]),3) for i,c in enumerate(CLord)}, flush=True)
print("[DONE]", flush=True)
