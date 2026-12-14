"""
Figure 1, Python panels (1I-1L): trajectory on the ForceAtlas2 layout and per-patient TDS. Run from the repository root:
    python plots/Figure_1/Figure_1.py            # all panels
    python plots/Figure_1/Figure_1.py 1I 1L      # selected panels
Needs the trajectory run in analysis/trajectory (all_cells_fa_coordinates.csv). Writes figures/Figure_1/.
R panels (1C-1H): Figure_1.R.
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
import anndata as ad
from scipy.stats import mannwhitneyu, kruskal
import matplotlib; matplotlib.use("Agg")
sys.path.insert(0, "functions")
import pubstyle
import matplotlib.pyplot as plt
import matplotlib.colors as mc
from matplotlib.lines import Line2D

REV = "data/revisions"
RD = f"{REV}/palantir_metacell/6_cells_noCCplus_clean"
FA_CSV = f"{RD}/forceatlas_projected_all_ptc/all_cells_fa_coordinates.csv"
SEED0 = f"{RD}/balanced_cells_patient_test/seed0_cells.csv"
EPI = f"{REV}/epithelial_scsn_scvi_v5/epithelial_scsn_annotated2.h5ad"
FIG = "figures/Figure_1"
PT = 'palantir_pseudotime'
FA_S = 1.0                                         # point size (pt^2) on the FA panels 1I-1K; the sparse ATC arm needs >= ~1
TDS = ['DIO1', 'DIO2', 'DUOX1', 'DUOX2', 'FOXE1', 'GLIS3', 'NKX2-1', 'PAX8', 'SLC26A4', 'SLC5A5', 'SLC5A8', 'TG', 'THRA', 'THRB',
       'TPO', 'TSHR']


def save(fig, name):
    fig.savefig(f"{FIG}/{name}.png", dpi=400); fig.savefig(f"{FIG}/{name}.pdf"); plt.close(fig)
    print(f"[SAVED] {FIG}/{name}.png/.pdf", flush=True)


def fa_panel(right=0.85):
    """square 1.9-in FA panel + colour-bar axes"""
    PANEL, LEFT, BOTTOM, TOP = 1.9, 0.25, 0.25, 0.15
    W, H = LEFT + PANEL + right, BOTTOM + PANEL + TOP
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([LEFT / W, BOTTOM / H, PANEL / W, PANEL / H])
    cax = fig.add_axes([(LEFT + PANEL + 0.08) / W, (BOTTOM + 0.2 * PANEL) / H, 0.06 / W, 0.6 * PANEL / H])
    return fig, ax, cax


def fa_frame(ax, xy):
    pad = 0.03 * np.ptp(xy, axis=0)
    ax.set_xlim(xy[:, 0].min() - pad[0], xy[:, 0].max() + pad[0]); ax.set_ylim(xy[:, 1].min() - pad[1], xy[:, 1].max() + pad[1])
    ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel('FA1'); ax.set_ylabel('FA2')


# ---- 1I: Palantir pseudotime (plasma truncated at 70% so the high end stays visible; capped at the 99th percentile)
def fig1I():
    pubstyle.apply()
    CMAP = mc.LinearSegmentedColormap.from_list('plasma_cut', plt.get_cmap('plasma')(np.linspace(0, 0.70, 256)))
    t = pd.read_csv(FA_CSV, index_col=0); s0 = pd.read_csv(SEED0, index_col=0)
    xy = t[['FA_1', 'FA_2']].values; v = t[PT].values
    vmax = float(np.nanpercentile(v, 99))
    order = np.argsort(v)                                              # latest pseudotime drawn on top
    fig, ax, cax = fa_panel()
    sct = ax.scatter(xy[order, 0], xy[order, 1], s=FA_S, c=v[order], cmap=CMAP, vmin=0, vmax=vmax, edgecolors='none', rasterized=True)
    start = s0[PT].idxmin(); si = t.index.get_loc(start)
    ax.scatter(*xy[si], s=40, marker='*', c='white', edgecolors='black', linewidths=0.5, zorder=5)
    ax.annotate('start', xy[si], xytext=(4, -6), textcoords='offset points', ha='left', va='top')
    fa_frame(ax, xy)
    cb = fig.colorbar(sct, cax=cax, ticks=[0, vmax]); cb.ax.set_yticklabels(['0', f'≥{vmax:.2f}'])
    cb.set_label('Palantir pseudotime', labelpad=2); cb.outline.set_linewidth(0.4); cb.ax.tick_params(length=1.5, width=0.4, pad=1)
    save(fig, "Fig1I_FA_pseudotime")


# ---- 1J: per-cell thyroid differentiation score (diverging, red = dedifferentiated)
def fig1J():
    pubstyle.apply()
    DIV_R = mc.LinearSegmentedColormap.from_list('div', ['#313695', '#4575b4', '#abd9e9', '#fde83a', '#fdae61', '#d73027',
                                                         '#a50026']).reversed()
    t = pd.read_csv(FA_CSV, index_col=0)
    xy = t[['FA_1', 'FA_2']].values; v = t['TDS_sc'].values
    lim = float(np.nanpercentile(np.abs(v), 98))                       # symmetric colour scale, capped at the 98th pct of |TDS|
    print(f"[1J] TDS colour scale +/-{lim:.2f}; ATC cells median {np.median(v[t['condition'] == 'ATC']):.2f}", flush=True)
    order = np.random.default_rng(0).permutation(len(t))
    fig, ax, cax = fa_panel()
    sct = ax.scatter(xy[order, 0], xy[order, 1], s=FA_S, c=v[order], cmap=DIV_R, norm=mc.TwoSlopeNorm(0, -lim, lim),
                     edgecolors='none', rasterized=True)
    fa_frame(ax, xy)
    step = 1.0 if lim >= 1.5 else 0.5                                  # raw TDS values on the colour bar
    ticks = np.arange(-np.floor(lim / step) * step, lim + 1e-9, step)
    cb = fig.colorbar(sct, cax=cax, ticks=ticks, extend='both'); cb.ax.set_yticklabels([f"{x:g}" for x in ticks])
    cb.set_label('Thyroid differentiation score', labelpad=2); cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(length=1.5, width=0.4, pad=1)
    save(fig, "Fig1J_FA_TDS")


# ---- 1K: diagnosis (draw order PTC -> healthy -> ATC; same point size and alpha 0.6 for all three)
def fig1K():
    pubstyle.apply()
    DX = [('PTC', '#9f435b', 'PTC'), ('healthy', '#13a89e', 'Healthy'), ('ATC', '#d66340', 'ATC')]
    t = pd.read_csv(FA_CSV, index_col=0)
    xy = t[['FA_1', 'FA_2']].values
    fig, ax, cax = fa_panel(right=1.35); cax.set_visible(False)
    hs = []
    for cond, colr, lab in DX:
        k = (t['condition'] == cond).values
        ax.scatter(xy[k, 0], xy[k, 1], s=FA_S, c=colr, alpha=0.6, edgecolors='none', rasterized=True)
        hs.append(Line2D([0], [0], marker='o', ls='', markersize=3.5, markerfacecolor=colr, markeredgecolor='none',
                         label=f"{lab} ({t.loc[k, 'sample'].nunique()} patients, {k.sum():,} cells)"))
    fa_frame(ax, xy)
    ax.legend(handles=hs[::-1], loc='upper left', bbox_to_anchor=(1.02, 1.0), frameon=False, handletextpad=0.2, borderaxespad=0)
    save(fig, "Fig1K_FA_diagnosis")


# ---- 1L: pseudobulk TDS per patient by diagnosis; Kruskal-Wallis + pairwise Wilcoxon rank-sum, Holm-adjusted
def fig1L():
    pubstyle.apply()
    DX = [('healthy', '#13a89e', 'Healthy'), ('PTC', '#9f435b', 'PTC'), ('ATC', '#d66340', 'ATC')]
    t = pd.read_csv(FA_CSV, index_col=0)
    A = ad.read_h5ad(EPI)
    A = A[t.index]
    C = A.layers['counts']; C = C if sp.issparse(C) else sp.csr_matrix(C)
    genes = [g for g in TDS if g in A.var_names]
    assert len(genes) == 16, f"TDS genes present: {len(genes)}"
    gi = [A.var_names.get_loc(g) for g in genes]
    cats = pd.Categorical(t['sample'].astype(str).values)
    ind = sp.csr_matrix((np.ones(len(t)), (cats.codes, np.arange(len(t)))), shape=(len(cats.categories), len(t)))
    S = ind @ C                                                       # patients x genes, summed counts
    lib = np.asarray(S.sum(1)).ravel()
    cpm = np.log2(np.asarray(S[:, gi].todense()) / lib[:, None] * 1e6 + 1)
    tds_pb = (cpm - np.median(cpm, axis=0)).mean(1)
    del A, C, S
    p = pd.DataFrame({'sample': cats.categories, 'TDS_pseudobulk': tds_pb}).set_index('sample')
    g = t.groupby('sample')
    p['condition'] = g['condition'].first(); p['n_cells'] = g.size(); p['TDS_sc_median'] = g['TDS_sc'].median()
    p.to_csv(f"{FIG}/Fig1L_patient_TDS.csv")

    col = 'TDS_pseudobulk'
    grp = {c: p.loc[p['condition'] == c, col].values for c, _, _ in DX}
    kw = kruskal(*grp.values())
    pairs = [('healthy', 'PTC'), ('PTC', 'ATC'), ('healthy', 'ATC')]
    raw = [mannwhitneyu(grp[a], grp[b], alternative='two-sided').pvalue for a, b in pairs]
    o = np.argsort(raw); adj = np.empty(3); run = 0
    for rank, i in enumerate(o):                                      # Holm step-down
        run = max(run, min(1.0, raw[i] * (3 - rank))); adj[i] = run
    lines = [f"Patients: " + ", ".join(f"{lab} {int((p['condition'] == c).sum())}" for c, _, lab in DX),
             f"Kruskal-Wallis p = {kw.pvalue:.2g}"]
    lines += [f"{a} vs {b}: Wilcoxon p = {r_:.2g}, Holm-adjusted p = {a_:.2g}" for (a, b), r_, a_ in zip(pairs, raw, adj)]
    open(f"{FIG}/Fig1L_patient_TDS_stats.txt", 'w').write("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)

    fig, ax = plt.subplots(figsize=(1.9, 2.3))
    rng = np.random.default_rng(0)
    for i, (c, colr, lab) in enumerate(DX):
        v = grp[c]
        ax.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=10, c=colr, edgecolors='white', linewidths=0.3, zorder=3)
        ax.hlines(np.median(v), i - 0.28, i + 0.28, color='black', lw=0.9, zorder=4)
    ymax, ymin = p[col].max(), p[col].min(); step = 0.11 * (ymax - ymin)
    pos = {'healthy': 0, 'PTC': 1, 'ATC': 2}
    fmt = lambda x: f"p = {x:.2g}" if x >= 1e-3 else f"p = {x:.1e}"
    for k, ((a, b), a_) in enumerate(zip(pairs, adj)):
        y = ymax + step * (k + 0.6)
        ax.plot([pos[a], pos[a], pos[b], pos[b]], [y - step * 0.25, y, y, y - step * 0.25], color='black', lw=0.5)
        ax.text((pos[a] + pos[b]) / 2, y + step * 0.05, fmt(a_), ha='center', va='bottom')
    ax.set_xticks(range(3)); ax.set_xticklabels([f"{lab}\n(n = {int((p['condition'] == c).sum())})" for c, _, lab in DX])
    ax.set_xlim(-0.6, 2.6); ax.set_ylim(ymin - step * 0.5, ymax + step * 4)
    ax.set_ylabel('Thyroid differentiation score\n(pseudobulk per patient)')
    ax.axhline(0, color='#9b9a95', lw=0.4, ls='--', zorder=1)
    fig.text(0.02, 0.005, f"Wilcoxon rank-sum, Holm-adjusted; Kruskal-Wallis p = {kw.pvalue:.1e}", ha='left', va='bottom',
             color='#52514e', fontsize=5)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    save(fig, "Fig1L_patient_TDS")


PANELS = {'1I': fig1I, '1J': fig1J, '1K': fig1K, '1L': fig1L}
if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    for k in [a.upper() for a in sys.argv[1:]] or PANELS:
        print(f"== panel {k}", flush=True); PANELS[k]()
