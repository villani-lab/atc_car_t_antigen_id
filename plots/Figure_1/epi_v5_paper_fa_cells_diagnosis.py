"""
R1 Comment 2 — PAPER FIGURE (restyle): diagnosis on the run-6 single-cell ForceAtlas2 layout, in the paper's diagnosis colours
(Healthy #13a89e, PTC #9f435b, ATC #d66340, sampled from the manuscript legend; user 2026-11-05), points at alpha 0.6.
Redraws from <RUN_DIR>/forceatlas_projected_all_ptc/all_cells_fa_coordinates.csv with the same layout, sizes, draw order
(PTC -> healthy -> ATC) and legend as epi_v5_cells_fa_project_figures.py, and OVERWRITES paper_FA_cells_diagnosis.png/.pdf
(aesthetic restyle of the same figure, user-requested). Run: CPU, env atc_seacells.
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
FIG = f"{D}/figures/paper_FA_cells_diagnosis"
ALPHA = float(os.environ.get("ALPHA", "0.6"))
DX = [('PTC', '#9f435b', 'PTC'), ('healthy', '#13a89e', 'Healthy'), ('ATC', '#d66340', 'ATC')]          # draw order

t = pd.read_csv(f"{D}/all_cells_fa_coordinates.csv", index_col=0)
xy = t[['FA_1', 'FA_2']].values
pad = 0.03 * np.ptp(xy, axis=0)
PANEL, LEFT, BOTTOM, TOP, RIGHT = 1.9, 0.25, 0.25, 0.15, 1.35
W, H = LEFT + PANEL + RIGHT, BOTTOM + PANEL + TOP
fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([LEFT / W, BOTTOM / H, PANEL / W, PANEL / H])                                   # square panel
hs = []
for cond, colr, lab in DX:
    k = (t['condition'] == cond).values
    ax.scatter(xy[k, 0], xy[k, 1], s=0.15 if cond == 'PTC' else 0.5, c=colr, alpha=ALPHA, edgecolors='none', rasterized=True)
    hs.append(Line2D([0], [0], marker='o', ls='', markersize=3.5, markerfacecolor=colr, markeredgecolor='none',
                     label=f"{lab} ({t.loc[k, 'sample'].nunique()} patients, {k.sum():,} cells)"))
ax.set_xlim(xy[:, 0].min() - pad[0], xy[:, 0].max() + pad[0]); ax.set_ylim(xy[:, 1].min() - pad[1], xy[:, 1].max() + pad[1])
ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel('FA1'); ax.set_ylabel('FA2')
ax.legend(handles=hs[::-1], loc='upper left', bbox_to_anchor=(1.02, 1.0), frameon=False, handletextpad=0.2, borderaxespad=0)
fig.savefig(FIG + ".png", dpi=400); fig.savefig(FIG + ".pdf"); plt.close(fig)
print(f"[SAVED] {FIG}.png/.pdf | alpha {ALPHA} | font {FONT}\n[DONE]", flush=True)
