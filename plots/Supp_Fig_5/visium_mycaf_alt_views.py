"""Alternative views of the IL13RA2-vs-myCAF spatial relationship (ATC-1+ATC-2), no thresholding.
A) continuous mean expression (z-scored within slide) vs distance from nearest myCAF-high spot,
   for IL13RA2, myCAF, and generic-tumor (EPCAM/KRT).
B) on-tissue maps per slide: IL13RA2 (Reds) with myCAF-high spots overlaid (blue x)."""
import numpy as np, scipy.sparse as sp
from scipy.spatial import cKDTree
import scanpy as sc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
matplotlib.rcParams['pdf.fonttype'] = 42; matplotlib.rcParams['ps.fonttype'] = 42

DATA = "data/revisions/GSE250521_ATC_visium"
PROC, FIG = f"{DATA}/processed", f"{DATA}/figures"
SLIDES = ['ATC-1', 'ATC-2']
MYCAF = ['ACTA2','TAGLN','MYH11','POSTN','PDGFRB','MYL9']
EPI   = ['EPCAM','KRT8','KRT18','KRT19']
QCAF = 0.80
BINS = np.arange(0, 14, 1.0); mid = 0.5 * (BINS[:-1] + BINS[1:])

def vec(a, g):
    x = a[:, g].X
    return np.asarray(x.todense()).ravel() if sp.issparse(x) else np.asarray(x).ravel()
def z(x):
    x = np.asarray(x, float); s = x.std(); return (x - x.mean())/s if s > 0 else x*0

zil, zcaf, zepi, dall = [], [], [], []
MAP = {}
for s in SLIDES:
    a = sc.read_h5ad(f"{PROC}/{s}.h5ad")
    sc.tl.score_genes(a, [g for g in MYCAF if g in a.var_names], score_name='myCAF', use_raw=False)
    sc.tl.score_genes(a, [g for g in EPI if g in a.var_names], score_name='EPI', use_raw=False)
    xy = a.obsm['spatial'].astype(float); med = np.median(cKDTree(xy).query(xy, k=2)[0][:, 1]); xyu = xy / med
    caf = a.obs['myCAF'].values.astype(float); caf_hi = caf >= np.quantile(caf, QCAF)
    il = vec(a, 'IL13RA2'); epi = a.obs['EPI'].values.astype(float)
    d = cKDTree(xyu[caf_hi]).query(xyu, k=1)[0]
    zil.append(z(il)); zcaf.append(z(caf)); zepi.append(z(epi)); dall.append(d)
    MAP[s] = (xy, il, caf_hi)

zil = np.concatenate(zil); zcaf = np.concatenate(zcaf); zepi = np.concatenate(zepi); d = np.concatenate(dall)
def profile(v):
    m = np.full(len(mid), np.nan); se = np.full(len(mid), np.nan)
    for i in range(len(mid)):
        k = (d >= BINS[i]) & (d < BINS[i+1])
        if k.sum() >= 8: m[i] = v[k].mean(); se[i] = v[k].std()/np.sqrt(k.sum())
    return m, se

# single horizontal row of 3: narrow+tall continuous panel, then two tissue maps
fig = plt.figure(figsize=(15, 7))
gs = fig.add_gridspec(1, 3, width_ratios=[2, 3, 3])
# A) continuous mean expression profiles (width -1/3, height x1.5)
axA = fig.add_subplot(gs[0, 0])
for v, name, col in [(zil, 'IL13RA2', '#9d0208'), (zcaf, 'myCAF', '#3182bd'), (zepi, 'generic tumor (EPCAM/KRT)', '#555555')]:
    m, se = profile(v); axA.plot(mid, m, '-o', ms=4, color=col, label=name)
    axA.fill_between(mid, m - se, m + se, color=col, alpha=0.15)
axA.axhline(0, color='grey', lw=0.8, ls='--')
axA.set_xlabel('distance from nearest myCAF-high spot\n(spot-spacing units ≈ ×100 µm)', fontsize=9)
axA.set_ylabel('mean expression (z-scored within slide)')
axA.set_title('A) Continuous expression vs\ndistance from myCAF (no threshold)', fontsize=10)
axA.legend(frameon=False, fontsize=8)
# B) on-tissue maps
map_axes = [fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2])]
for j, s in enumerate(SLIDES):
    ax = map_axes[j]
    xy, il, caf_hi = MAP[s]; pos = il > 0
    ax.scatter(xy[~pos, 0], xy[~pos, 1], s=5, c='#ececec', edgecolors='none')
    sctr = ax.scatter(xy[pos, 0], xy[pos, 1], s=8, c=il[pos], cmap='Reds',
                      vmin=0, vmax=np.quantile(il[pos], 0.98), edgecolors='none')
    ax.scatter(xy[caf_hi, 0], xy[caf_hi, 1], s=14, marker='x', c='#1f4e9c', linewidths=0.6, label='myCAF-high')
    ax.invert_yaxis(); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(f'B) {s}: IL13RA2 (red) + myCAF-high (blue ×)', fontsize=11)
    if j == 0: ax.legend(fontsize=8, loc='upper right')
    fig.colorbar(sctr, ax=ax, shrink=0.6, label='IL13RA2 (log-norm)')
fig.suptitle('Alternative views: IL13RA2 forms an expression shell offset from the myCAF niche', y=1.0, fontsize=13)
fig.tight_layout()
fig.savefig(f"{FIG}/IL13RA2_vs_myCAF_alt_views.pdf", bbox_inches='tight')
fig.savefig(f"{FIG}/IL13RA2_vs_myCAF_alt_views.png", dpi=170, bbox_inches='tight'); plt.close()
mI, _ = profile(zil); print("peak IL13RA2 z at distance:", round(float(mid[np.nanargmax(mI)]), 1), "spots", flush=True)
print("[SAVED]", f"{FIG}/IL13RA2_vs_myCAF_alt_views.png\n[DONE]", flush=True)
