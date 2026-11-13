"""
Figure 2 d/e + Visium panel.
 d) dotplot over clustM (5,4,2,1,0): pEMT score + LAMB3,TNC,SERPINE1/2,SERPINB2,PLAUR,TGFB1,
    FAP,DCN,LUM,CD68,CD163  (CAF + macrophage markers = contamination check)
 e) pEMT vs IL13RA2 per-cell correlation (ATC Mesench_dediff)
 Visium: ATC-1/2/3 combined panel — H&E, IL13RA2, CD70, pEMT, SERPINE1, PLAUR, CD68, myCAF score
Run: CPU, brownlab_cpu_env.
"""
import os, gzip, io
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import pearsonr, spearmanr
from scipy.spatial import cKDTree
import scanpy as sc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import matplotlib.colors as mc
matplotlib.rcParams['pdf.fonttype'] = 42   # editable text in Illustrator
matplotlib.rcParams['ps.fonttype'] = 42
from matplotlib.collections import EllipseCollection
from PIL import Image

V5 = "data/revisions/epithelial_scsn_scvi_v5"
FIG = f"{V5}/figures/paper"; os.makedirs(FIG, exist_ok=True)
VDATA = "data/revisions/GSE250521_ATC_visium"
PEMT = ['SERPINE1','TGFBI','MMP10','LAMC2','P4HA2','PDPN','ITGA5','LAMA3','CDH13','TNC','MMP2','EMP3','INHBA','LAMB3','VIM']
MYCAF = ['ACTA2','TAGLN','MYH11','POSTN','PDGFRB','MYL9']
CMAP = mc.LinearSegmentedColormap.from_list('wor', ['#ffffff', '#febd68', '#9d0208'])


def vec(a, g):
    if g not in a.var_names: return None
    x = a[:, g].X
    return np.asarray(x.todense()).ravel() if sp.issparse(x) else np.asarray(x).ravel()


# =============== d) + e) on the ATC Mesench re-embedding ===============
re = sc.read_h5ad(f"{V5}/atc_mesench_reembed.h5ad")
sc.tl.score_genes(re, [g for g in PEMT if g in re.var_names], score_name='pEMT_sc', use_raw=False)
CLord = ['5', '4', '2', '1', '0']
GENES = ['LAMB3','TNC','SERPINE1','SERPINE2','SERPINB2','PLAUR','TGFB1','FAP','DCN','LUM','CD68','CD163']
rows = ['pEMT'] + [g for g in GENES if g in re.var_names]
cl = re.obs['clustM'].astype(str).values

# build per (row, cluster): size=pct, colorval=mean (scaled per row)
size = np.zeros((len(rows), len(CLord))); cval = np.zeros_like(size)
for ri, r in enumerate(rows):
    v = re.obs['pEMT_sc'].values if r == 'pEMT' else vec(re, r)
    for ci, c in enumerate(CLord):
        m = cl == c
        if r == 'pEMT':
            size[ri, ci] = 100.0; cval[ri, ci] = v[m].mean()
        else:
            size[ri, ci] = (v[m] > 0).mean() * 100; cval[ri, ci] = v[m][v[m] > 0].mean() if (v[m] > 0).any() else 0
    lo, hi = cval[ri].min(), cval[ri].max()
    cval[ri] = (cval[ri] - lo) / (hi - lo) if hi > lo else 0.0
fig, ax = plt.subplots(figsize=(0.7 * len(CLord) + 2.5, 0.42 * len(rows) + 1.5))
for ri in range(len(rows)):
    for ci in range(len(CLord)):
        ax.scatter(ci, len(rows) - 1 - ri, s=size[ri, ci] * 3 + 4, c=[CMAP(cval[ri, ci])], edgecolors='grey', linewidths=0.3)
ax.set_xticks(range(len(CLord))); ax.set_xticklabels([f'c{c}' for c in CLord])
ax.set_yticks(range(len(rows))); ax.set_yticklabels(rows[::-1], fontsize=9)
ax.set_xlim(-0.6, len(CLord) - 0.4); ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_title('Fig 2d: pEMT + CAF/macrophage markers (clustM 5>4>2>1>0)', fontsize=10)
sm = plt.cm.ScalarMappable(cmap=CMAP); sm.set_array([]); fig.colorbar(sm, ax=ax, shrink=0.5, label='mean expr (row-scaled)')
fig.tight_layout(); fig.savefig(f"{FIG}/Fig2d_pEMT_CAF_macro_dotplot.pdf", bbox_inches='tight')
fig.savefig(f"{FIG}/Fig2d_pEMT_CAF_macro_dotplot.png", dpi=200, bbox_inches='tight'); plt.close()
print("[2d] saved; CAF/macro genes present:", [g for g in ['FAP','DCN','LUM','CD68','CD163'] if g in re.var_names], flush=True)

# e) pEMT vs IL13RA2 correlation (ATC Mesench_dediff = whole reembed)
il = vec(re, 'IL13RA2'); pe = re.obs['pEMT_sc'].values
rp, pp = pearsonr(il, pe); rs, ps = spearmanr(il, pe)
fig, ax = plt.subplots(figsize=(5.2, 5))
ax.scatter(il, pe, s=14, alpha=0.4, color='#3b3b6d', edgecolors='none', rasterized=True)
b1, b0 = np.polyfit(il, pe, 1); xs = np.linspace(il.min(), il.max(), 50); ax.plot(xs, b1 * xs + b0, color='#e41a1c', lw=2)
ax.set_xlabel('IL13RA2 (log-norm)'); ax.set_ylabel('p-EMT signature score')
ax.set_title(f'Fig 2e: IL13RA2 vs p-EMT (ATC Mesench, n={re.n_obs})\nPearson r={rp:.2f}  Spearman ρ={rs:.2f} (p={ps:.1e})', fontsize=10)
fig.tight_layout(); fig.savefig(f"{FIG}/Fig2e_IL13RA2_vs_pEMT.pdf", bbox_inches='tight')
fig.savefig(f"{FIG}/Fig2e_IL13RA2_vs_pEMT.png", dpi=200, bbox_inches='tight'); plt.close()
print(f"[2e] IL13RA2 vs pEMT: r={rp:.3f} rho={rs:.3f}", flush=True)

# =============== Visium panel: ATC-1/2/3 ===============
SL = ['ATC-1', 'ATC-2', 'ATC-3']
COLS = [('H&E', 'he'), ('IL13RA2', 'gene'), ('CD70', 'gene'), ('p-EMT', 'score'),
        ('SERPINE1', 'gene'), ('PLAUR', 'gene'), ('CD68', 'gene'), ('myCAF', 'mycaf')]


def he(s):
    with gzip.open(f"{VDATA}/{s}/raw/tissue_hires_image.png.gz", 'rb') as f:
        return np.array(Image.open(io.BytesIO(f.read())))


def spots(ax, xy, diam, array=None, cmap=None, vmin=None, vmax=None, fc=None, ec='none', lw=0.0):
    e = EllipseCollection(diam, diam, 0, units='xy', offsets=xy, transOffset=ax.transData, edgecolors=ec, linewidths=lw)
    if array is not None: e.set_array(array); e.set_cmap(cmap); e.set_clim(vmin, vmax)
    else: e.set_facecolor(fc)
    ax.add_collection(e); return e


GENE_CMAP = 'Reds'; SCORE_CMAP = 'RdBu_r'
def colval(a, title, kind):
    if kind == 'score': return a.obs['pEMT_sc'].values
    if kind == 'mycaf': return a.obs['myCAF'].values
    return vec(a, title)

# preload the 3 samples (+myCAF) and set a shared color limit per column (comparable across samples)
AD = {}
for s in SL:
    a = sc.read_h5ad(f"{VDATA}/processed/{s}.h5ad")
    sc.tl.score_genes(a, [g for g in MYCAF if g in a.var_names], score_name='myCAF', use_raw=False)
    AD[s] = a
vmax_col = {}
for ci, (title, kind) in enumerate(COLS):
    if kind == 'he': continue
    pooled = []
    for s in SL:
        v = colval(AD[s], title, kind)
        if v is None: continue
        pooled.append(np.abs(v) if kind in ('score', 'mycaf') else v[v > 0])
    pooled = np.concatenate(pooled) if pooled else np.array([1.0])
    vmax_col[ci] = float(np.nanpercentile(pooled, 98)) or 1.0

fig, axes = plt.subplots(len(SL), len(COLS), figsize=(2.9 * len(COLS), 2.9 * len(SL)), squeeze=False)
for ri, s in enumerate(SL):
    a = AD[s]
    xy = a.obsm['spatial'].astype(float); d, _ = cKDTree(xy).query(xy, k=2); diam = np.median(d[:, 1]) * 0.92
    img = he(s)
    for ci, (title, kind) in enumerate(COLS):
        ax = axes[ri][ci]
        if ri == 0: ax.set_title(title, fontsize=11)
        if ci == 0: ax.set_ylabel(s, fontsize=11)
        if kind == 'he':
            ax.imshow(img); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([]); continue
        mm = (xy.max(0) - xy.min(0)) * 0.03
        ax.set_xlim(xy[:, 0].min() - mm[0], xy[:, 0].max() + mm[0]); ax.set_ylim(xy[:, 1].min() - mm[1], xy[:, 1].max() + mm[1])
        ax.invert_yaxis(); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
        vm = vmax_col[ci]
        if kind in ('score', 'mycaf'):
            spots(ax, xy, diam, array=colval(a, title, kind), cmap=SCORE_CMAP, vmin=-vm, vmax=vm)
        else:
            v = colval(a, title, kind)
            if v is None: ax.text(0.5, 0.5, 'NA', ha='center', transform=ax.transAxes); continue
            nz = v > 0
            if (~nz).any(): spots(ax, xy[~nz], diam, fc='white', ec='#dddddd', lw=0.1)
            spots(ax, xy[nz], diam, array=v[nz], cmap=GENE_CMAP, vmin=0, vmax=vm)
fig.suptitle('Figure 2: ATC Visium (GSE250521) — IL13RA2/CD70 vs p-EMT, SERPINE1, PLAUR, CD68, myCAF', y=1.0, fontsize=12)
fig.tight_layout()
# one colorbar under each data column (genes: log1p norm. expr 0->98pct shared across samples; scores: signature)
for ci, (title, kind) in enumerate(COLS):
    if kind == 'he': continue
    vm = vmax_col[ci]
    if kind in ('score', 'mycaf'):
        sm = plt.cm.ScalarMappable(cmap=SCORE_CMAP, norm=mc.Normalize(-vm, vm)); lbl = 'signature score'
    else:
        sm = plt.cm.ScalarMappable(cmap=GENE_CMAP, norm=mc.Normalize(0, vm)); lbl = 'log1p norm. expr'
    sm.set_array([])
    pos = axes[-1][ci].get_position()
    cax = fig.add_axes([pos.x0 + pos.width * 0.12, pos.y0 - 0.030, pos.width * 0.76, 0.010])
    cb = fig.colorbar(sm, cax=cax, orientation='horizontal')
    cb.set_ticks([0 if kind not in ('score', 'mycaf') else -vm, vm] if kind not in ('score', 'mycaf') else [-vm, 0, vm])
    cb.ax.tick_params(labelsize=6, length=2, pad=1); cb.set_label(lbl, fontsize=6, labelpad=1)
fig.savefig(f"{FIG}/Fig2_visium_ATC123_panel.pdf", bbox_inches='tight')
fig.savefig(f"{FIG}/Fig2_visium_ATC123_panel.png", dpi=170, bbox_inches='tight'); plt.close()
print("[visium] saved ATC-1/2/3 panel", flush=True)
print("[DONE]", flush=True)
