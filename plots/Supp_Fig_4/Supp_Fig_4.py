"""
Supplementary Figure 4, Python panel (S4F): ATC candidates on the ForceAtlas2 layout. Run from the repository root:
    python plots/Supp_Fig_4/Supp_Fig_4.py
Needs the trajectory run in analysis/trajectory (all_cells_fa_coordinates.csv). Writes figures/Supp_Fig_4/.
R panels (S4A-S4E): Supp_Fig_4.R.
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
import anndata as ad
import matplotlib; matplotlib.use("Agg")
sys.path.insert(0, "functions")
import pubstyle
import matplotlib.pyplot as plt
import matplotlib.colors as mc

REV = "data/revisions"
FA_CSV = f"{REV}/palantir_metacell/6_cells_noCCplus_clean/forceatlas_projected_all_ptc/all_cells_fa_coordinates.csv"
V5 = f"{REV}/epithelial_scsn_scvi_v5/epithelial_scsn_annotated2.h5ad"
FIG = "figures/Supp_Fig_4"
CLOUD = '#d4d3cd'
EXPR_CMAP = mc.LinearSegmentedColormap.from_list('expr', ['#fde83a', '#fdae61', '#d73027', '#a50026'])


# ---- S4F: per-cell log1p(counts / library size * 1e4); grey = not detected; colour capped at the 99th percentile of
# expressing cells; square 0.95-in panels
def figS4F():
    pubstyle.apply()
    ROWS = [("ATC antigens", ["TMEM158", "IL13RA2", "CD163L1", "FZD1", "CD70"])]
    t = pd.read_csv(FA_CSV, index_col=0)
    genes = list(dict.fromkeys(g for _, gs in ROWS for g in gs))
    A = ad.read_h5ad(V5)
    A = A[t.index]
    missing = [g for g in genes if g not in A.var_names]
    assert not missing, f"genes missing from the object: {missing}"
    C = A.layers['counts']; C = C if sp.issparse(C) else sp.csr_matrix(C)
    lib = np.asarray(C.sum(1)).ravel()
    Cg = A[:, genes].layers['counts']; Cg = Cg.toarray() if sp.issparse(Cg) else np.asarray(Cg)
    del A, C
    EXPR = pd.DataFrame(np.log1p(Cg / lib[:, None] * 1e4), index=t.index, columns=genes)
    POS = pd.DataFrame(Cg > 0, index=t.index, columns=genes)
    print(f"[CELLS] {len(t)}")
    print("[EXPR] % cells detected (all / ATC / PTC / healthy):")
    for g in genes:
        print(f"  {g}: " + " / ".join(f"{100 * POS.loc[(t['condition'] == c) if c != 'all' else slice(None), g].mean():.1f}"
                                      for c in ['all', 'ATC', 'PTC', 'healthy']), flush=True)

    xy = t[['FA_1', 'FA_2']].values
    pad = 0.03 * np.ptp(xy, axis=0)
    XL, YL = (xy[:, 0].min() - pad[0], xy[:, 0].max() + pad[0]), (xy[:, 1].min() - pad[1], xy[:, 1].max() + pad[1])
    PANEL, CBW, GAPX, GAPY, LEFT, TOP, BOTTOM = 0.95, 0.05, 0.42, 0.34, 0.42, 0.22, 0.12
    ncol = max(len(g) for _, g in ROWS)
    W, H = LEFT + ncol * (PANEL + GAPX), TOP + len(ROWS) * (PANEL + GAPY) + BOTTOM
    fig = plt.figure(figsize=(W, H))
    for r, (row_lab, gs) in enumerate(ROWS):
        y0 = H - TOP - (r + 1) * PANEL - r * GAPY
        fig.text(0.06 / W, (y0 + PANEL / 2) / H, row_lab, rotation=90, ha='center', va='center', fontweight='bold')
        for c, g in enumerate(gs):
            x0 = LEFT + c * (PANEL + GAPX)
            ax = fig.add_axes([x0 / W, y0 / H, PANEL / W, PANEL / H])
            x = EXPR[g].values; pos = POS[g].values
            gmax = float(np.percentile(x[pos], 99)) if pos.any() else 1.0
            ax.scatter(xy[~pos, 0], xy[~pos, 1], s=0.08, c=CLOUD, edgecolors='none', rasterized=True, zorder=1)
            oi = np.where(pos)[0][np.argsort(x[pos])]
            sct = ax.scatter(xy[oi, 0], xy[oi, 1], s=0.15, c=x[oi], cmap=EXPR_CMAP, vmin=0, vmax=gmax, edgecolors='none',
                             rasterized=True, zorder=2)
            ax.set_xlim(*XL); ax.set_ylim(*YL); ax.set_xticks([]); ax.set_yticks([])
            ax.set_xlabel('FA1'); ax.set_ylabel('FA2' if c == 0 else '')
            ax.set_title(g, fontstyle='italic')
            cax = fig.add_axes([(x0 + PANEL + 0.05) / W, y0 / H, CBW / W, 0.55 * PANEL / H])
            cb = fig.colorbar(sct, cax=cax, ticks=[0, gmax]); cb.ax.set_yticklabels(['0', f'≥{gmax:.1f}'])
            cb.outline.set_linewidth(0.4); cb.ax.tick_params(length=1.5, width=0.4, pad=1)
    fig.text((W - GAPX) / W, 0.02 / H, 'colour = log-normalised expression per cell; grey = not detected', ha='right',
             va='bottom', color='#52514e')
    fig.savefig(f"{FIG}/SuppFig4F_FA_ATC_antigens.png", dpi=400); fig.savefig(f"{FIG}/SuppFig4F_FA_ATC_antigens.pdf"); plt.close(fig)


PANELS = {'S4F': figS4F}
if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    for k in [a.upper() for a in sys.argv[1:]] or PANELS:
        print(f"== panel {k}", flush=True); PANELS[k]()
