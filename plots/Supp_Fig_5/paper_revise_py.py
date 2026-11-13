"""Revise Fig2d (pEMT z-scored w/ own legend; genes = normalized expr, shared scale; flipped;
compressed; black borders) and Fig2e (IL13RA2 vs pEMT, EXCLUDING IL13RA2==0 cells)."""
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import pearsonr, spearmanr
import scanpy as sc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import matplotlib.colors as mc
from matplotlib.lines import Line2D
matplotlib.rcParams['pdf.fonttype'] = 42   # editable text in Illustrator (not per-glyph paths)
matplotlib.rcParams['ps.fonttype'] = 42

V5 = "data/revisions/epithelial_scsn_scvi_v5"
FIG = f"{V5}/figures/paper"
PEMT = ['SERPINE1','TGFBI','MMP10','LAMC2','P4HA2','PDPN','ITGA5','LAMA3','CDH13','TNC','MMP2','EMP3','INHBA','LAMB3','VIM']
GENES = ['LAMB3','TNC','SERPINE1','SERPINE2','PLAUR','CXCL8','TGFB1','FAP','DCN','LUM','PTPRC','CD68','STAB1','CD163']
WOR = mc.LinearSegmentedColormap.from_list('wor', ['#ffffff','#febd68','#9d0208'])
DIV = mc.LinearSegmentedColormap.from_list('div', ['#053061','#ffffff','#67001f'])
CLord = ['5','4','2','1','0']
CNAME = {'5':'IL13RA2+ cluster 1','4':'IL13RA2+ cluster 2','2':'Dedifferentiated','1':'matrix-secretory/quiescent','0':'Epithelial retained'}

re = sc.read_h5ad(f"{V5}/atc_mesench_reembed.h5ad")
sc.tl.score_genes(re, [g for g in PEMT if g in re.var_names], score_name='pEMT_sc', use_raw=False)
cl = re.obs['clustM'].astype(str).values
def vec(g):
    x = re[:, g].X; return np.asarray(x.todense()).ravel() if sp.issparse(x) else np.asarray(x).ravel()
genes = [g for g in GENES if g in re.var_names]

# per (cluster, gene): pct + avg(expressing); pEMT: mean + pct>0
G_avg = np.zeros((len(CLord), len(genes))); G_pct = np.zeros_like(G_avg)
pE_mean = np.zeros(len(CLord)); pE_pct = np.zeros(len(CLord))
for i, c in enumerate(CLord):
    m = cl == c; pe = re.obs['pEMT_sc'].values[m]
    pE_mean[i] = pe.mean(); pE_pct[i] = (pe > 0).mean() * 100
    for j, g in enumerate(genes):
        v = vec(g)[m]; G_pct[i, j] = (v > 0).mean() * 100; G_avg[i, j] = v.mean()
gmax = G_avg.max(); pmax = np.abs(pE_mean).max()

# FLIPPED + compressed: features on x (pEMT first), clusters on y (5 top)
SFULL = 100 * 2.2 + 6   # every cell has a pEMT score -> score dot at full size, color = mean score
cols = ['pEMT'] + genes
fig, ax = plt.subplots(figsize=(0.46 * len(cols) + 2.2, 0.42 * len(CLord) + 1.2))
for i, c in enumerate(CLord):
    yy = len(CLord) - 1 - i
    ax.scatter(0, yy, s=SFULL, c=[DIV((pE_mean[i] / pmax + 1) / 2)], edgecolors='black', linewidths=0.5)
    for j, g in enumerate(genes):
        ax.scatter(j + 1, yy, s=G_pct[i, j] * 2.2 + 6, c=[WOR(G_avg[i, j] / gmax if gmax > 0 else 0)],
                   edgecolors='black', linewidths=0.5)
ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=45, ha='right', fontsize=9)
ax.set_yticks(range(len(CLord))); ax.set_yticklabels([CNAME[c] for c in CLord[::-1]], fontsize=9)
ax.set_xlim(-0.6, len(cols) - 0.4); ax.set_ylim(-0.6, len(CLord) - 0.4)
ax.axvline(0.5, color='grey', lw=0.6, ls='--')
sm1 = plt.cm.ScalarMappable(cmap=WOR, norm=mc.Normalize(0, gmax)); sm1.set_array([])
cb1 = fig.colorbar(sm1, ax=ax, shrink=0.45, pad=0.02, location='right'); cb1.set_label('norm. expr (genes)', fontsize=8)
sm2 = plt.cm.ScalarMappable(cmap=DIV, norm=mc.Normalize(-pmax, pmax)); sm2.set_array([])
cb2 = fig.colorbar(sm2, ax=ax, shrink=0.45, pad=0.10, location='right'); cb2.set_label('pEMT score', fontsize=8)
size_handles = [Line2D([0],[0], marker='o', ls='', markerfacecolor='lightgrey', markeredgecolor='black',
                       markersize=np.sqrt(p*2.2+6), label=f'{p}%') for p in [25,50,75,100]]
fig.legend(handles=size_handles, title='% expressing (genes)', loc='upper center',
           bbox_to_anchor=(0.42,-0.02), ncol=4, frameon=False, fontsize=8, title_fontsize=8,
           columnspacing=1.8, handletextpad=0.6)
ax.set_title('Fig 2g: pEMT + CAF/macrophage markers', fontsize=10)
fig.tight_layout()
fig.savefig(f"{FIG}/Fig2G_pEMT_CAF_macro_dotplot.pdf", bbox_inches='tight')
fig.savefig(f"{FIG}/Fig2G_pEMT_CAF_macro_dotplot.png", dpi=200, bbox_inches='tight'); plt.close()
print("[2d] revised; genes:", genes, flush=True)

# Fig2e: EXCLUDE IL13RA2==0 cells
il = vec('IL13RA2'); pe = re.obs['pEMT_sc'].values
mask = il > 0; ilm, pem = il[mask], pe[mask]
rp, pp = pearsonr(ilm, pem); rs, ps = spearmanr(ilm, pem)
fig, ax = plt.subplots(figsize=(5.2, 5))
ax.scatter(ilm, pem, s=16, alpha=0.45, color='#3b3b6d', edgecolors='none', rasterized=True)
b1, b0 = np.polyfit(ilm, pem, 1); xs = np.linspace(ilm.min(), ilm.max(), 50); ax.plot(xs, b1 * xs + b0, color='#e41a1c', lw=2)
ax.set_xlabel('IL13RA2 (log-norm)'); ax.set_ylabel('p-EMT signature score')
ax.set_title(f'Fig 2e: IL13RA2 vs p-EMT (IL13RA2+ cells only, n={mask.sum()})\nPearson r={rp:.2f}  Spearman rho={rs:.2f} (p={ps:.1e})', fontsize=10)
fig.tight_layout(); fig.savefig(f"{FIG}/Fig2e_IL13RA2_vs_pEMT.pdf", bbox_inches='tight')
fig.savefig(f"{FIG}/Fig2e_IL13RA2_vs_pEMT.png", dpi=200, bbox_inches='tight'); plt.close()
print(f"[2e] IL13RA2+ only n={mask.sum()}: r={rp:.3f} rho={rs:.3f}", flush=True)
print("[DONE]", flush=True)
