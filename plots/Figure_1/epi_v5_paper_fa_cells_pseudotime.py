"""
R1 Comment 2 — PAPER FIGURE (restyle): Palantir pseudotime on the run-6 single-cell ForceAtlas2 layout. Viridis' pale-yellow
end was hard to see in Illustrator (user 2026-11-05) -> colormap = matplotlib 'plasma' truncated to its first 70% (CMAP_CUT; dark purple
-> magenta -> coral red; 85% still read as pale yellow-orange on white in Illustrator). Same data, layout, 99th-percentile cap and start marker as
epi_v5_cells_fa_project_figures.py (start star now white with black edge so it shows on dark purple).
OVERWRITES <RUN_DIR>/forceatlas_projected_all_ptc/figures/paper_FA_cells_pseudotime.png/.pdf. Run: CPU, env atc_seacells.
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
sys.path.insert(0, "functions")
import pubstyle; FONT = pubstyle.apply()
import matplotlib.pyplot as plt
import matplotlib.colors as mc

REV = "data/revisions"
RD = os.environ.get("RUN_DIR", f"{REV}/palantir_metacell/6_cells_noCCplus_clean")
D = f"{RD}/forceatlas_projected_all_ptc"
FIG = f"{D}/figures/paper_FA_cells_pseudotime"
PT = 'palantir_pseudotime'
CUT = float(os.environ.get('CMAP_CUT', '0.70'))           # plasma truncated at CUT: ends in coral red, not pale orange/yellow
CMAP = mc.LinearSegmentedColormap.from_list('plasma_cut', plt.get_cmap('plasma')(np.linspace(0, CUT, 256)))

t = pd.read_csv(f"{D}/all_cells_fa_coordinates.csv", index_col=0)
s0 = pd.read_csv(f"{RD}/balanced_cells_patient_test/seed0_cells.csv", index_col=0)
xy = t[['FA_1', 'FA_2']].values; v = t[PT].values
vmax = float(np.nanpercentile(v, 99))
pad = 0.03 * np.ptp(xy, axis=0)
order = np.random.default_rng(0).permutation(len(t))
PANEL, LEFT, BOTTOM, TOP, RIGHT = 1.9, 0.25, 0.25, 0.15, 0.85
W, H = LEFT + PANEL + RIGHT, BOTTOM + PANEL + TOP
fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([LEFT / W, BOTTOM / H, PANEL / W, PANEL / H])
cax = fig.add_axes([(LEFT + PANEL + 0.08) / W, (BOTTOM + 0.2 * PANEL) / H, 0.06 / W, 0.6 * PANEL / H])
sct = ax.scatter(xy[order, 0], xy[order, 1], s=0.3, c=v[order], cmap=CMAP, vmin=0, vmax=vmax, edgecolors='none', rasterized=True)
start = s0[PT].idxmin(); si = t.index.get_loc(start)
ax.scatter(*xy[si], s=40, marker='*', c='white', edgecolors='black', linewidths=0.5, zorder=5)
ax.annotate('start', xy[si], xytext=(4, -6), textcoords='offset points', ha='left', va='top')
ax.set_xlim(xy[:, 0].min() - pad[0], xy[:, 0].max() + pad[0]); ax.set_ylim(xy[:, 1].min() - pad[1], xy[:, 1].max() + pad[1])
ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel('FA1'); ax.set_ylabel('FA2')
cb = fig.colorbar(sct, cax=cax, ticks=[0, vmax]); cb.ax.set_yticklabels(['0', f'≥{vmax:.2f}'])
cb.set_label('Palantir pseudotime', labelpad=2); cb.outline.set_linewidth(0.4); cb.ax.tick_params(length=1.5, width=0.4, pad=1)
fig.savefig(FIG + ".png", dpi=400); fig.savefig(FIG + ".pdf"); plt.close(fig)
print(f"[SAVED] {FIG}.png/.pdf | plasma 0-{CUT} | cap {vmax:.2f} | font {FONT}\n[DONE]", flush=True)
