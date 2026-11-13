"""
Trajectory step 3: ForceAtlas2 layout of the patient-balanced cell set (seed 0 = balanced_cells_patient_test/seed0_cells.csv:
all ATC + healthy cells + the patient-balanced PTC cells) and placement of every other PTC cell onto it.
Layout: kNN 15 on per-cell X_pca_harmony (state space) -> sc.tl.draw_graph FA2, random init, seed 0.
Placement of held-out PTC cells (and of their Palantir pseudotime): distance-weighted mean over their 15 nearest layout cells
in X_pca_harmony, weights exp(-d / d_5th); leave-one-out checked on layout cells.
Writes <RUN_DIR>/forceatlas_projected_all_ptc/all_cells_fa_coordinates.csv (read by the Fig. 1I-L, Supp. Fig. 2H and
Supp. Fig. 4F panels) and figures/FA_cells_projection_check.png/.pdf (leave-one-out check).
"""
import os, sys
import numpy as np, pandas as pd
import anndata as ad, scanpy as sc
from sklearn.neighbors import NearestNeighbors
import matplotlib; matplotlib.use("Agg")
sys.path.insert(0, "functions")
import pubstyle; FONT = pubstyle.apply()
import matplotlib.pyplot as plt

REV = "data/revisions"
RD = os.environ.get("RUN_DIR", f"{REV}/palantir_metacell/6_cells_noCCplus_clean")
SPACE, SEED0 = f"{RD}/state_space/cell_space.h5ad", f"{RD}/balanced_cells_patient_test/seed0_cells.csv"
OUT = f"{RD}/forceatlas_projected_all_ptc"
os.makedirs(f"{OUT}/figures", exist_ok=True)
REP, K, AK, PT = 'X_pca_harmony', 15, 5, 'palantir_pseudotime'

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

# ---------------------------------------------------------------- leave-one-out projection check
fig, axes = plt.subplots(1, 3, figsize=(4.8, 1.6))
for ax, (j, lab, rr) in zip(axes, [(0, 'FA1', r_fa[0]), (1, 'FA2', r_fa[1]), (2, 'pseudotime', r_pt)]):
    true = V[:, j]; est = loo[:, j]
    ax.scatter(true, est, s=0.3, c='#52514e', edgecolors='none', rasterized=True)
    lo, hi = min(true.min(), est.min()), max(true.max(), est.max()); ax.plot([lo, hi], [lo, hi], ls='--', lw=0.5, c='#9b9a95')
    ax.set_xlabel(f'{lab}, layout'); ax.set_ylabel(f'{lab}, from neighbours'); ax.set_title(f'r = {rr:.2f}')
    ax.set_xticks([]); ax.set_yticks([])
fig.tight_layout()
fig.savefig(f"{OUT}/figures/FA_cells_projection_check.png", dpi=400); fig.savefig(f"{OUT}/figures/FA_cells_projection_check.pdf")
plt.close(fig)
print("[DONE]", flush=True)
