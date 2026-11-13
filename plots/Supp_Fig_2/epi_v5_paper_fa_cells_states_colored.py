"""
R1 Comment 2 — PAPER FIGURE: epi_v5 epithelial states on the run-6 single-cell ForceAtlas2 layout in ONE scatter, coloured with
the manuscript's state palette (paper_recolor.R / paper_revise.R clust_col; same level order and labels as the Fig. 1 UMAP and
barplots). Complements the faceted paper_FA_cells_states (kept). Most numerous states drawn first so rare states (squamous,
cycling) stay visible. Square panel, pubstyle. Writes <RUN_DIR>/forceatlas_projected_all_ptc/figures/
paper_FA_cells_states_colored.png/.pdf (refuses if exists unless OVERWRITE=1). Run: CPU, env atc_seacells.
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
sys.path.insert(0, "functions")
import pubstyle; FONT = pubstyle.apply()
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

REV = "data/revisions"
RD = os.environ.get("RUN_DIR", f"{REV}/palantir_metacell/6_cells_noCCplus_clean")
D = f"{RD}/forceatlas_projected_all_ptc"
FIG = f"{D}/figures/paper_FA_cells_states_colored"
if os.path.exists(FIG + ".png") and os.environ.get("OVERWRITE", "0") != "1":
    sys.exit(f"[REFUSING] {FIG}.png exists (OVERWRITE=1 for a restyle of the same figure)")
ALPHA = float(os.environ.get("ALPHA", "1.0"))
CLUST_LV = ["Thyrocytes", "Mesenchymal_dediff", "ISG_high", "Squamous_transdiff", "Mesenchymal_dediff_cycling"]
CLUST_COL = {"Thyrocytes": "#f05006", "Mesenchymal_dediff": "#fca00c", "ISG_high": "#ce763b",
             "Squamous_transdiff": "#40916c", "Mesenchymal_dediff_cycling": "#473335"}

t = pd.read_csv(f"{D}/all_cells_fa_coordinates.csv", index_col=0)
xy = t[['FA_1', 'FA_2']].values
n = t['epi_v5_annot'].value_counts()
assert set(n.index) <= set(CLUST_LV), f"unexpected states {set(n.index) - set(CLUST_LV)}"
draw = [s for s in n.index]                                         # most numerous first
pad = 0.03 * np.ptp(xy, axis=0)
PANEL, LEFT, BOTTOM, TOP, RIGHT = 1.9, 0.25, 0.25, 0.15, 1.45
W, H = LEFT + PANEL + RIGHT, BOTTOM + PANEL + TOP
fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([LEFT / W, BOTTOM / H, PANEL / W, PANEL / H])
for s in draw:
    k = (t['epi_v5_annot'] == s).values
    ax.scatter(xy[k, 0], xy[k, 1], s=0.2 if n[s] > 10000 else 0.5, c=CLUST_COL[s], alpha=ALPHA, edgecolors='none', rasterized=True)
hs = [Line2D([0], [0], marker='o', ls='', markersize=3.5, markerfacecolor=CLUST_COL[s], markeredgecolor='none',
             label=f"{s} ({n.get(s, 0):,})") for s in CLUST_LV if s in n.index]
ax.set_xlim(xy[:, 0].min() - pad[0], xy[:, 0].max() + pad[0]); ax.set_ylim(xy[:, 1].min() - pad[1], xy[:, 1].max() + pad[1])
ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel('FA1'); ax.set_ylabel('FA2')
ax.legend(handles=hs, title='cluster', loc='upper left', bbox_to_anchor=(1.02, 1.0), frameon=False, handletextpad=0.2,
          borderaxespad=0, alignment='left')
fig.savefig(FIG + ".png", dpi=400); fig.savefig(FIG + ".pdf"); plt.close(fig)
print(f"[SAVED] {FIG}.png/.pdf | {n.to_dict()} | font {FONT}\n[DONE]", flush=True)
