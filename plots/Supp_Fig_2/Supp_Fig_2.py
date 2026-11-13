"""
Supplementary Figure 2, Python panel (S2H): epithelial subsets on the ForceAtlas2 layout. Run from the repository root:
    python plots/Supp_Fig_2/Supp_Fig_2.py
Needs the trajectory run in analysis/trajectory (all_cells_fa_coordinates.csv). Writes figures/Supp_Fig_2/.
R panels (S2A-S2G, S2I): Supp_Fig_2.R.
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
sys.path.insert(0, "functions")
import pubstyle
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

RD = "data/revisions/palantir_metacell/6_cells_noCCplus_clean"
FA_CSV = f"{RD}/forceatlas_projected_all_ptc/all_cells_fa_coordinates.csv"
FIG = "figures/Supp_Fig_2"
CLUST_LV = ["Thyrocytes", "Mesenchymal_dediff", "ISG_high", "Squamous_transdiff", "Mesenchymal_dediff_cycling"]
CLUST_COL = {"Thyrocytes": "#f05006", "Mesenchymal_dediff": "#fca00c", "ISG_high": "#ce763b",
             "Squamous_transdiff": "#40916c", "Mesenchymal_dediff_cycling": "#473335"}


# ---- S2H: epithelial subsets in one scatter (most numerous drawn first so rare subsets stay visible)
def figS2H():
    pubstyle.apply()
    t = pd.read_csv(FA_CSV, index_col=0)
    xy = t[['FA_1', 'FA_2']].values
    n = t['epi_v5_annot'].value_counts()
    assert set(n.index) <= set(CLUST_LV), f"unexpected states {set(n.index) - set(CLUST_LV)}"
    pad = 0.03 * np.ptp(xy, axis=0)
    PANEL, LEFT, BOTTOM, TOP, RIGHT = 1.9, 0.25, 0.25, 0.15, 1.45
    W, H = LEFT + PANEL + RIGHT, BOTTOM + PANEL + TOP
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([LEFT / W, BOTTOM / H, PANEL / W, PANEL / H])
    for s in n.index:
        k = (t['epi_v5_annot'] == s).values
        ax.scatter(xy[k, 0], xy[k, 1], s=0.2 if n[s] > 10000 else 0.5, c=CLUST_COL[s], edgecolors='none', rasterized=True)
    hs = [Line2D([0], [0], marker='o', ls='', markersize=3.5, markerfacecolor=CLUST_COL[s], markeredgecolor='none',
                 label=f"{s} ({n.get(s, 0):,})") for s in CLUST_LV if s in n.index]
    ax.set_xlim(xy[:, 0].min() - pad[0], xy[:, 0].max() + pad[0]); ax.set_ylim(xy[:, 1].min() - pad[1], xy[:, 1].max() + pad[1])
    ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel('FA1'); ax.set_ylabel('FA2')
    ax.legend(handles=hs, title='cluster', loc='upper left', bbox_to_anchor=(1.02, 1.0), frameon=False, handletextpad=0.2,
              borderaxespad=0, alignment='left')
    fig.savefig(f"{FIG}/SuppFig2H_FA_epithelial_subsets.png", dpi=400); fig.savefig(f"{FIG}/SuppFig2H_FA_epithelial_subsets.pdf")
    plt.close(fig)


PANELS = {'S2H': figS2H}
if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    for k in [a.upper() for a in sys.argv[1:]] or PANELS:
        print(f"== panel {k}", flush=True); PANELS[k]()
