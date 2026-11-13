"""
R1 Comment 2 — run 5 (single cells): ForceAtlas2 of the patient-balanced cell set (seed 0 = balanced_cells_patient_test/
seed0_cells.csv: all ATC + healthy cells + 2,601 patient-balanced PTC cells) and every other PTC cell placed onto it.
Layout: kNN 15 on per-cell X_pca_harmony (run-5 state space) -> sc.tl.draw_graph FA2, random init, seed 0.
Placement of held-out PTC cells (and of their Palantir pseudotime): distance-weighted mean over their 15 nearest layout cells
in X_pca_harmony, weights exp(-d / d_5th) (same rule as the run-4 metacell projection); leave-one-out checked on layout cells.
Expression: per-cell log1p(counts / library size * 1e4) from layers['counts'] of the epi_v5 object; TDS = per-cell TDS_sc
(score_genes on the 16 TCGA genes, the Fig 1 score). Paper style (pubstyle, theme_classic, 6 pt), square panels, points
rasterised. Gene colour scales cap at the 99th percentile of expressing cells (one cell can otherwise flatten the scale).
Writes NEW 5_cells_noCCplus/forceatlas_projected_all_ptc/ (refuses if exists): all_cells_fa_coordinates.csv +
figures paper_FA_cells_{diagnosis,pseudotime,TDS,antigens,states}.png/.pdf and FA_cells_projection_check.png.
Run: CPU, env atc_seacells.
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
import anndata as ad, scanpy as sc
from sklearn.neighbors import NearestNeighbors
import matplotlib; matplotlib.use("Agg")
sys.path.insert(0, "functions")
import pubstyle; FONT = pubstyle.apply()
import matplotlib.pyplot as plt
import matplotlib.colors as mc
from matplotlib.lines import Line2D

REV = "data/revisions"
RD = os.environ.get("RUN_DIR", f"{REV}/palantir_metacell/5_cells_noCCplus")
SPACE, SEED0 = f"{RD}/state_space/cell_space.h5ad", f"{RD}/balanced_cells_patient_test/seed0_cells.csv"
V5 = f"{REV}/epithelial_scsn_scvi_v5/epithelial_scsn_annotated2.h5ad"
OUT = f"{RD}/forceatlas_projected_all_ptc"
if os.path.exists(OUT):
    sys.exit(f"[REFUSING] {OUT} exists")
os.makedirs(f"{OUT}/figures")
REP, K, AK, PT = 'X_pca_harmony', 15, 5, 'palantir_pseudotime'
ROWS = [("ATC antigens", ["TMEM158", "IL13RA2", "CD163L1", "FZD1", "CD70"]),
        ("PTC antigens", ["DCSTAMP", "IGSF1", "CLDN16", "GABRB2", "FZD1", "DUOX2"])]
DX = [('PTC', '#eb6834', 'PTC'), ('healthy', '#2a78d6', 'Healthy'), ('ATC', '#1baf7a', 'ATC')]          # draw order
STATES = ['Thyrocytes', 'ISG_high', 'Mesenchymal_dediff', 'Mesenchymal_dediff_cycling', 'Squamous_transdiff']
ST_LAB = {'Thyrocytes': 'Thyrocytes', 'ISG_high': 'ISG-high', 'Mesenchymal_dediff': 'Mesenchymal dediff.',
          'Mesenchymal_dediff_cycling': 'Cycling dediff.', 'Squamous_transdiff': 'Squamous transdiff.'}
CLOUD = '#d4d3cd'
EXPR_CMAP = mc.LinearSegmentedColormap.from_list('expr', ['#fde83a', '#fdae61', '#d73027', '#a50026'])
DIV_R = mc.LinearSegmentedColormap.from_list('div', ['#313695', '#4575b4', '#abd9e9', '#fde83a', '#fdae61', '#d73027',
                                                     '#a50026']).reversed()

# ---------------------------------------------------------------- layout + placement
S = ad.read_h5ad(SPACE); o = S.obs.copy(); Z = np.asarray(S.obsm[REP], dtype=np.float32)
for c in ['sample', 'condition', 'epi_v5_annot']:
    o[c] = o[c].astype(str)
s0 = pd.read_csv(SEED0, index_col=0)
assert s0.index.isin(o.index).all(), "seed-0 cells missing from the state space"
tr = o.index.isin(s0.index); held = ~tr
assert (o.loc[held, 'condition'] == 'PTC').all(), "held-out cells should all be PTC"
b = ad.AnnData(obs=o[tr].copy(), obsm={REP: Z[tr]})
sc.pp.neighbors(b, use_rep=REP, n_neighbors=K, random_state=0)
sc.tl.draw_graph(b, layout='fa', init_pos=None, random_state=0)
FA = np.asarray(b.obsm['X_draw_graph_fa'], dtype=float)
pt_tr = s0.reindex(b.obs_names)[PT].values.astype(float)
print(f"[LAYOUT] FA2 on {b.n_obs} balanced cells ({b.obs['condition'].value_counts().to_dict()}) | font {FONT}", flush=True)


def place(Xnew, Xref, Vref, drop_self=False):
    d, i = NearestNeighbors(n_neighbors=K + (1 if drop_self else 0)).fit(Xref).kneighbors(Xnew)
    if drop_self:
        d, i = d[:, 1:], i[:, 1:]
    w = np.exp(-d / np.maximum(d[:, [AK - 1]], 1e-12)); w /= w.sum(1, keepdims=True)
    return np.einsum('rk,rkc->rc', w, Vref[i]), d[:, 0]


V = np.column_stack([FA, pt_tr])
loo, _ = place(Z[tr], Z[tr], V, drop_self=True)
span = np.ptp(FA, axis=0).max()
r_fa = [np.corrcoef(FA[:, c], loo[:, c])[0, 1] for c in range(2)]
r_pt = np.corrcoef(pt_tr, loo[:, 2])[0, 1]
disp = np.linalg.norm(loo[:, :2] - FA, axis=1) / span
print(f"[CHECK] leave-one-out on layout cells: FA r {r_fa[0]:.3f} / {r_fa[1]:.3f}, median shift {np.median(disp):.3f} of span; "
      f"pseudotime r {r_pt:.3f}, median |error| {np.median(np.abs(loo[:, 2] - pt_tr)):.3f}", flush=True)
Vh, nnd = place(Z[held], Z[tr], V)
nn_tr = NearestNeighbors(n_neighbors=2).fit(Z[tr]).kneighbors(Z[tr])[0][:, 1]
print(f"[PLACE] {held.sum()} held-out PTC cells | {(nnd > 2 * np.median(nn_tr)).mean():.1%} >2x farther than layout "
      f"neighbours", flush=True)

t = o[['sample', 'condition', 'epi_v5_annot', 'TDS_sc']].copy()
t['FA_1'] = np.nan; t['FA_2'] = np.nan; t[PT] = np.nan
t.loc[b.obs_names, ['FA_1', 'FA_2']] = FA; t.loc[b.obs_names, PT] = pt_tr
t.loc[o.index[held], ['FA_1', 'FA_2']] = Vh[:, :2]; t.loc[o.index[held], PT] = Vh[:, 2]
t['placed'] = held
t.to_csv(f"{OUT}/all_cells_fa_coordinates.csv")
print("[PT] median pseudotime by diagnosis (all cells):", t.groupby('condition')[PT].median().round(3).to_dict(), flush=True)

# ---------------------------------------------------------------- expression for the antigen genes
A = ad.read_h5ad(V5)
A = A[t.index]
C = A.layers['counts']; C = C if sp.issparse(C) else sp.csr_matrix(C)
lib = np.asarray(C.sum(1)).ravel()
genes = list(dict.fromkeys(g for _, gs in ROWS for g in gs))
missing = [g for g in genes if g not in A.var_names]
assert not missing, f"genes missing: {missing}"
Cg = A[:, genes].layers['counts']; Cg = Cg.toarray() if sp.issparse(Cg) else np.asarray(Cg)
EXPR = pd.DataFrame(np.log1p(Cg / lib[:, None] * 1e4), index=t.index, columns=genes)
POS = pd.DataFrame(Cg > 0, index=t.index, columns=genes)
del A, C
print("[EXPR] detected in % of cells: " + ", ".join(f"{g} {100 * POS[g].mean():.1f}" for g in genes), flush=True)

# ---------------------------------------------------------------- figures
xy = t[['FA_1', 'FA_2']].values
pad = 0.03 * np.ptp(xy, axis=0)
XL, YL = (xy[:, 0].min() - pad[0], xy[:, 0].max() + pad[0]), (xy[:, 1].min() - pad[1], xy[:, 1].max() + pad[1])
order = np.random.default_rng(0).permutation(len(t))


def frame(ax, ylab=True):
    ax.set_xlim(*XL); ax.set_ylim(*YL); ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel('FA1'); ax.set_ylabel('FA2' if ylab else '')


def save(fig, name):
    fig.savefig(f"{OUT}/figures/{name}.png", dpi=400); fig.savefig(f"{OUT}/figures/{name}.pdf"); plt.close(fig)
    print(f"[SAVED] {OUT}/figures/{name}.png", flush=True)


def single(right=0.85):
    PANEL, LEFT, BOTTOM, TOP = 1.9, 0.25, 0.25, 0.15
    W, H = LEFT + PANEL + right, BOTTOM + PANEL + TOP
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([LEFT / W, BOTTOM / H, PANEL / W, PANEL / H])
    cax = fig.add_axes([(LEFT + PANEL + 0.08) / W, (BOTTOM + 0.2 * PANEL) / H, 0.06 / W, 0.6 * PANEL / H])
    return fig, ax, cax


# diagnosis
fig, ax, cax = single(right=1.35); cax.set_visible(False)
hs = []
for cond, colr, lab in DX:
    k = (t['condition'] == cond).values
    ax.scatter(xy[k, 0], xy[k, 1], s=0.15 if cond == 'PTC' else 0.5, c=colr, edgecolors='none', rasterized=True)
    hs.append(Line2D([0], [0], marker='o', ls='', markersize=3.5, markerfacecolor=colr, markeredgecolor='none',
                     label=f"{lab} ({t.loc[k, 'sample'].nunique()} patients, {k.sum():,} cells)"))
frame(ax)
ax.legend(handles=hs[::-1], loc='upper left', bbox_to_anchor=(1.02, 1.0), frameon=False, handletextpad=0.2, borderaxespad=0)
save(fig, "paper_FA_cells_diagnosis")

# pseudotime (viridis; cap at the 99th percentile so the bulk of cells is not compressed)
v = t[PT].values; vmax = float(np.nanpercentile(v, 99))
fig, ax, cax = single()
sct = ax.scatter(xy[order, 0], xy[order, 1], s=0.2, c=v[order], cmap='viridis', vmin=0, vmax=vmax, edgecolors='none',
                 rasterized=True)
start = s0[PT].idxmin(); si = t.index.get_loc(start)
ax.scatter(*xy[si], s=40, marker='*', c='black', edgecolors='white', linewidths=0.4, zorder=5)
ax.annotate('start', xy[si], xytext=(4, -6), textcoords='offset points', ha='left', va='top')
frame(ax)
cb = fig.colorbar(sct, cax=cax, ticks=[0, vmax]); cb.ax.set_yticklabels(['0', f'≥{vmax:.2f}'])
cb.set_label('Palantir pseudotime', labelpad=2); cb.outline.set_linewidth(0.4); cb.ax.tick_params(length=1.5, width=0.4, pad=1)
save(fig, "paper_FA_cells_pseudotime")

# TDS (per-cell score, diverging, red = dedifferentiated)
v = t['TDS_sc'].values; lim = float(np.nanpercentile(np.abs(v), 98))
fig, ax, cax = single()
sct = ax.scatter(xy[order, 0], xy[order, 1], s=0.2, c=v[order], cmap=DIV_R, norm=mc.TwoSlopeNorm(0, -lim, lim),
                 edgecolors='none', rasterized=True)
frame(ax)
cb = fig.colorbar(sct, cax=cax, ticks=[-lim, 0, lim]); cb.ax.set_yticklabels(['dedifferentiated', '0', 'differentiated'])
cb.set_label('Thyroid differentiation score', labelpad=2); cb.outline.set_linewidth(0.4)
cb.ax.tick_params(length=1.5, width=0.4, pad=1)
save(fig, "paper_FA_cells_TDS")

# antigens (2 rows, square panels)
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
        frame(ax, ylab=(c == 0)); ax.set_title(g, fontstyle='italic')
        cax = fig.add_axes([(x0 + PANEL + 0.05) / W, y0 / H, CBW / W, 0.55 * PANEL / H])
        cb = fig.colorbar(sct, cax=cax, ticks=[0, gmax]); cb.ax.set_yticklabels(['0', f'≥{gmax:.1f}'])
        cb.outline.set_linewidth(0.4); cb.ax.tick_params(length=1.5, width=0.4, pad=1)
fig.text((W - GAPX) / W, 0.02 / H, 'colour = log-normalised expression per cell; grey = not detected', ha='right',
         va='bottom', color='#52514e')
save(fig, "paper_FA_cells_antigens")

# states (small multiples)
PANEL, GAPX, LEFT, BOTTOM, TOP = 1.0, 0.18, 0.25, 0.25, 0.2
st = [s_ for s_ in STATES if (t['epi_v5_annot'] == s_).any()]
W, H = LEFT + len(st) * (PANEL + GAPX), BOTTOM + PANEL + TOP
fig = plt.figure(figsize=(W, H))
for c, s_ in enumerate(st):
    ax = fig.add_axes([(LEFT + c * (PANEL + GAPX)) / W, BOTTOM / H, PANEL / W, PANEL / H])
    k = (t['epi_v5_annot'] == s_).values
    ax.scatter(xy[~k, 0], xy[~k, 1], s=0.08, c=CLOUD, edgecolors='none', rasterized=True)
    ax.scatter(xy[k, 0], xy[k, 1], s=0.15, c='#2a78d6', edgecolors='none', rasterized=True)
    frame(ax, ylab=(c == 0)); ax.set_title(f"{ST_LAB[s_]} ({k.sum():,})")
save(fig, "paper_FA_cells_states")

# projection check
pubstyle.apply()
fig, axes = plt.subplots(1, 3, figsize=(4.8, 1.6))
for ax, (j, lab, rr) in zip(axes, [(0, 'FA1', r_fa[0]), (1, 'FA2', r_fa[1]), (2, 'pseudotime', r_pt)]):
    true = V[:, j]; est = loo[:, j]
    ax.scatter(true, est, s=0.3, c='#52514e', edgecolors='none', rasterized=True)
    lo, hi = min(true.min(), est.min()), max(true.max(), est.max()); ax.plot([lo, hi], [lo, hi], ls='--', lw=0.5, c='#9b9a95')
    ax.set_xlabel(f'{lab}, layout'); ax.set_ylabel(f'{lab}, from neighbours'); ax.set_title(f'r = {rr:.2f}')
    ax.set_xticks([]); ax.set_yticks([])
fig.tight_layout(); save(fig, "FA_cells_projection_check")
print("[DONE]", flush=True)
