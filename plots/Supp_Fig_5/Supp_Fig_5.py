"""
Supplementary Figure 5 (S5A-S5D): ATC mesenchymal dedifferentiated sub-states and the IL13RA2 / p-EMT / myCAF relationship.
Run from the repository root:
    python plots/Supp_Fig_5/Supp_Fig_5.py            # all panels
    python plots/Supp_Fig_5/Supp_Fig_5.py S5C        # selected panels
S5A-C use the ATC mesenchymal re-embedding (analysis/epithelial/atc_mesench_*); S5D the processed Visium sections
(analysis/visium). Writes figures/Supp_Fig_5/.
"""
import os, sys
from functools import lru_cache
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import spearmanr
from scipy.spatial import cKDTree
import scanpy as sc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import matplotlib.colors as mc
from matplotlib.lines import Line2D
matplotlib.rcParams['pdf.fonttype'] = 42   # editable text in Illustrator
matplotlib.rcParams['ps.fonttype'] = 42

V5 = "data/revisions/epithelial_scsn_scvi_v5"
FIG = "figures/Supp_Fig_5"
TDS_GENES = ['DIO1','DIO2','DUOX1','DUOX2','FOXE1','GLIS3','NKX2-1','PAX8','SLC26A4','SLC5A5','SLC5A8','TG','THRA','THRB','TPO','TSHR']
PEMT = ['SERPINE1','TGFBI','MMP10','LAMC2','P4HA2','PDPN','ITGA5','LAMA3','CDH13','TNC','MMP2','EMP3','INHBA','LAMB3','VIM']
GENES = ['IL13RA2','CD70','TMEM158','FZD1','CD163L1','EPCAM','CDH1','TG','TSHR','TPO','FN1','VIM','CDH2','IGFBP5','IGFBP7','NUPR1','AGR2','KRT8','KRT18','KRT19']
GENES_5B = ['LAMB3','TNC','SERPINE1','SERPINE2','PLAUR','CXCL8','TGFB1','FAP','DCN','LUM','PTPRC','CD68','STAB1','CD163']
WOR = mc.LinearSegmentedColormap.from_list('wor', ['#ffffff','#febd68','#9d0208'])
DIV = mc.LinearSegmentedColormap.from_list('div', ['#053061','#ffffff','#67001f'])
CLord = ['5','4','2','1','0']
CNAME = {'5':'IL13RA2+ cluster 1','4':'IL13RA2+ cluster 2','2':'Dedifferentiated','1':'matrix-secretory/quiescent','0':'Epithelial retained'}


@lru_cache(maxsize=1)
def reembed():
    return sc.read_h5ad(f"{V5}/atc_mesench_reembed.h5ad")


def gvec(a, g):
    x = a[:, g].X
    return np.asarray(x.todense()).ravel() if sp.issparse(x) else np.asarray(x).ravel()


# ---- S5A: TDS (own diverging scale, per-subcluster mean) + lineage / EMT genes (normalised expression, shared scale)
def figS5A():
    re = reembed()
    sc.tl.score_genes(re, [g for g in TDS_GENES if g in re.var_names], score_name='TDS_sc', use_raw=False)
    cl = re.obs['clustM'].astype(str).values
    vec = lambda g: gvec(re, g)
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
    ax.set_title('TDS + lineage/EMT markers', fontsize=10)
    fig.tight_layout()
    fig.savefig(f"{FIG}/SuppFig5A_TDS_marker_dotplot.pdf", bbox_inches='tight')
    fig.savefig(f"{FIG}/SuppFig5A_TDS_marker_dotplot.png", dpi=200, bbox_inches='tight'); plt.close()


# ---- S5B: p-EMT score (own diverging scale) + leading-edge, p-EMT and CAF / macrophage marker genes
def figS5B():
    re = reembed()
    sc.tl.score_genes(re, [g for g in PEMT if g in re.var_names], score_name='pEMT_sc', use_raw=False)
    vec = lambda g: gvec(re, g)
    cl = re.obs['clustM'].astype(str).values
    genes = [g for g in GENES_5B if g in re.var_names]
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
    ax.set_title('pEMT + CAF/macrophage markers', fontsize=10)
    fig.tight_layout()
    fig.savefig(f"{FIG}/SuppFig5B_pEMT_dotplot.pdf", bbox_inches='tight')
    fig.savefig(f"{FIG}/SuppFig5B_pEMT_dotplot.png", dpi=200, bbox_inches='tight'); plt.close()


# ---- S5C: IL13RA2 vs p-EMT score; points = IL13RA2-expressing cells (linear fit). Reported statistic = patient level:
# pseudobulk of all cells per ATC patient (IL13RA2 = 0 cells included), IL13RA2 log2(CPM + 1) vs pseudobulk p-EMT
# (mean of the p-EMT genes' log2(CPM + 1), each median-centred across patients); two-sided Spearman
def figS5C():
    re = reembed()
    sc.tl.score_genes(re, [g for g in PEMT if g in re.var_names], score_name='pEMT_sc', use_raw=False)
    vec = lambda g: gvec(re, g)
    il = vec('IL13RA2'); pe = re.obs['pEMT_sc'].values
    mask = il > 0; ilm, pem = il[mask], pe[mask]
    C = re.layers['counts']; C = C if sp.issparse(C) else sp.csr_matrix(C)
    cats = pd.Categorical(re.obs['sample'].astype(str).values)
    ind = sp.csr_matrix((np.ones(re.n_obs), (cats.codes, np.arange(re.n_obs))), shape=(len(cats.categories), re.n_obs))
    S = ind @ C; lib = np.asarray(S.sum(1)).ravel()                   # patients x genes, summed counts
    lcpm = lambda idx: np.log2(np.asarray(S[:, idx].todense()) / lib[:, None] * 1e6 + 1)
    il_pb = lcpm([re.var_names.get_loc('IL13RA2')]).ravel()
    pc = lcpm([re.var_names.get_loc(g) for g in PEMT if g in re.var_names])
    pe_pb = (pc - np.median(pc, axis=0)).mean(1)
    rs_pt, ps_pt = spearmanr(il_pb, pe_pb)
    pd.DataFrame({'patient': cats.categories, 'n_cells': np.asarray(ind.sum(1)).ravel().astype(int),
                  'IL13RA2_log2CPM': il_pb, 'pEMT_pseudobulk': pe_pb}).to_csv(f"{FIG}/SuppFig5C_patient_pseudobulk.csv", index=False)
    print(f"[S5C] patient-level Spearman rho = {rs_pt:.2f}, p = {ps_pt:.2g} (n = {len(cats.categories)} patients)", flush=True)
    fig, ax = plt.subplots(figsize=(5.2, 5))
    ax.scatter(ilm, pem, s=16, alpha=0.45, color='#3b3b6d', edgecolors='none', rasterized=True)
    b1, b0 = np.polyfit(ilm, pem, 1); xs = np.linspace(ilm.min(), ilm.max(), 50); ax.plot(xs, b1 * xs + b0, color='#e41a1c', lw=2)
    ax.set_xlabel('IL13RA2 (log-norm)'); ax.set_ylabel('p-EMT signature score')
    ax.set_title(f'IL13RA2 vs p-EMT (points: IL13RA2+ cells, n={mask.sum()})\n'
                 f'patient-level Spearman rho={rs_pt:.2f}, p={ps_pt:.2g} (n={len(cats.categories)} patients)', fontsize=10)
    fig.tight_layout(); fig.savefig(f"{FIG}/SuppFig5C_IL13RA2_vs_pEMT.pdf", bbox_inches='tight')
    fig.savefig(f"{FIG}/SuppFig5C_IL13RA2_vs_pEMT.png", dpi=200, bbox_inches='tight'); plt.close()


# ---- S5D: IL13RA2, myCAF score and EPCAM/KRT vs distance from the nearest myCAF-high spot (ATC-1 + ATC-2, z-scored within
# section, mean +/- SEM), and on-tissue IL13RA2 maps with myCAF-high spots marked
def figS5D():
    DATA = "data/revisions/GSE250521_ATC_visium"
    PROC = f"{DATA}/processed"
    SLIDES = ['ATC-1', 'ATC-2']
    MYCAF = ['ACTA2','TAGLN','MYH11','POSTN','PDGFRB','MYL9']
    EPI   = ['EPCAM','KRT8','KRT18','KRT19']
    QCAF = 0.80
    BINS = np.arange(0, 14, 1.0); mid = 0.5 * (BINS[:-1] + BINS[1:])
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
        il = gvec(a, 'IL13RA2'); epi = a.obs['EPI'].values.astype(float)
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
    fig.savefig(f"{FIG}/SuppFig5D_visium_IL13RA2_vs_myCAF.pdf", bbox_inches='tight')
    fig.savefig(f"{FIG}/SuppFig5D_visium_IL13RA2_vs_myCAF.png", dpi=170, bbox_inches='tight'); plt.close()
    mI, _ = profile(zil); print("peak IL13RA2 z at distance:", round(float(mid[np.nanargmax(mI)]), 1), "spots", flush=True)


PANELS = {'S5A': figS5A, 'S5B': figS5B, 'S5C': figS5C, 'S5D': figS5D}
if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    for k in [a.upper() for a in sys.argv[1:]] or PANELS:
        print(f"== panel {k}", flush=True); PANELS[k]()
