"""
R1 Comment 2 — single-cell (no metacells) version of the patient-balanced pseudotime test (user 2026-11-05).
State space = SPACE (default palantir_metacell/5_cells_noCCplus/state_space/cell_space.h5ad: run-2 recipe with the extended
proliferation list + histone families also kept out of HVG selection; per-cell X_pca_harmony, 300 dims, 88,340 sc cells).
For seeds 0..N_SEEDS-1: keep every ATC and healthy cell; draw PTC cells balanced by patient down to the ATC cell count
(round-robin over PTC patients in a random order, one random cell per patient per round; same rule as the metacell draw).
Palantir on the cells: diffusion map on X_pca_harmony (10 comps, knn 30, seed 0), multiscale n_eigs 10, run_palantir knn 30,
1,200 waypoints (Palantir default), seed 20. Start = healthy thyrocyte cell with the highest neighbourhood-averaged TDS
(mean TDS_sc over its 30 nearest healthy-thyrocyte neighbours; robust to single-cell noise; identical in every draw).
Unit = patient (median pseudotime of its cells in the draw). Per draw: ATC vs PTC two-sided Wilcoxon rank-sum, AUC,
difference of medians, patient-level Spearman pseudotime ~ TDS; cell-level Spearman; median pseudotime per epi_v5 state
(to see where cycling lands). Across draws: per-draw p-values + one test on draw-averaged patient pseudotime.
Writes NEW <SPACE dir>/../balanced_cells_patient_test/ (refuses if exists): per_patient_per_draw.csv, per_draw_tests.csv,
state_pseudotime_per_draw.csv, patient_mean_pseudotime.csv, seed0_cells.csv, summary.txt,
patient_pseudotime_by_diagnosis.png/.pdf (pubstyle). Run: CPU, env atc_seacells.
"""
import os, sys
import numpy as np, pandas as pd
import anndata as ad
import matplotlib; matplotlib.use("Agg")
import palantir
sys.path.insert(0, "functions")
import pubstyle
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.neighbors import NearestNeighbors

P = "data/revisions/palantir_metacell"
SPACE = os.environ.get("SPACE", f"{P}/5_cells_noCCplus/state_space/cell_space.h5ad")
OUT = os.environ.get("OUT", os.path.join(os.path.dirname(os.path.dirname(SPACE)), "balanced_cells_patient_test"))
REP = "X_pca_harmony"
N_SEEDS = int(os.environ.get("N_SEEDS", "20"))
NJOBS = int(os.environ.get("LSB_DJOB_NUMPROC", "8"))
PT = 'palantir_pseudotime'
DX = [('healthy', '#2a78d6', 'Healthy'), ('PTC', '#eb6834', 'PTC'), ('ATC', '#1baf7a', 'ATC')]
if os.path.exists(OUT):
    sys.exit(f"[REFUSING] {OUT} exists")


def draw_by_patient(o, n_target, seed):
    rng = np.random.default_rng(seed)
    ptc = np.asarray(o.index[o['condition'] == 'PTC'])
    pats = o.loc[ptc, 'sample'].astype(str)
    pools = {p: list(rng.permutation(np.asarray(pats.index[pats == p]))) for p in sorted(pats.unique())}
    order = list(rng.permutation(sorted(pools)))
    picked, level = [], 0
    while len(picked) < n_target:
        took = False
        for p in order:
            if len(picked) >= n_target: break
            if level < len(pools[p]):
                picked.append(pools[p][level]); took = True
        if not took: break
        level += 1
    return set(picked)


def wilcoxon(a, b):
    U, p = mannwhitneyu(a, b, alternative='two-sided')
    return float(p), float(U / (len(a) * len(b)))


A = ad.read_h5ad(SPACE)
o = A.obs.copy()
for c in ['sample', 'condition', 'epi_v5_annot']:
    o[c] = o[c].astype(str)
n_atc = int((o['condition'] == 'ATC').sum())
print(f"[LOAD] {A.n_obs} cells | {o['condition'].value_counts().to_dict()} | space {SPACE} | params {dict(A.uns.get('space_params', {}))}",
      flush=True)

# start cell: neighbourhood-averaged TDS among healthy thyrocytes (same cell in every draw)
ht = np.where((o['condition'] == 'healthy') & (o['epi_v5_annot'] == 'Thyrocytes'))[0]
Zh = np.asarray(A.obsm[REP])[ht]
_, nb = NearestNeighbors(n_neighbors=30).fit(Zh).kneighbors(Zh)
tds_s = o['TDS_sc'].values[ht][nb].mean(1)
early = o.index[ht[np.argmax(tds_s)]]
print(f"[START] {early} | sample {o.loc[early, 'sample']} | own TDS {o.loc[early, 'TDS_sc']:.2f}, neighbourhood TDS "
      f"{tds_s.max():.2f} (max of {len(ht)} healthy thyrocytes)", flush=True)

pp_rows, t_rows, st_rows = [], [], []
for seed in range(N_SEEDS):
    pick = draw_by_patient(o, n_atc, seed)
    keep = np.array([(c != 'PTC') or (i in pick) for i, c in zip(o.index, o['condition'])])
    m = ad.AnnData(obs=o[keep].copy(), obsm={REP: np.asarray(A.obsm[REP])[keep]})
    palantir.utils.run_diffusion_maps(m, pca_key=REP, n_components=10, knn=30, seed=0)
    palantir.utils.determine_multiscale_space(m, n_eigs=10)
    palantir.core.run_palantir(m, early, knn=30, num_waypoints=1200, n_jobs=NJOBS, use_early_cell_as_start=True, seed=20)
    s = m.obs
    fp = m.obsm['palantir_fate_probabilities']
    terms = list(fp.columns) if isinstance(fp, pd.DataFrame) else []
    d = s.groupby('sample', observed=True).agg(condition=('condition', 'first'), n_cells=(PT, 'size'),
                                              pt_median=(PT, 'median'), tds_median=('TDS_sc', 'median')).reset_index()
    d['seed'] = seed; pp_rows.append(d)
    st = s.groupby('epi_v5_annot', observed=True)[PT].median(); st_rows.append(st.rename(seed))
    a = d.loc[d['condition'] == 'ATC', 'pt_median'].values; b = d.loc[d['condition'] == 'PTC', 'pt_median'].values
    p, auc = wilcoxon(a, b)
    t_rows.append(dict(seed=seed, n_cells=m.n_obs, n_ATC_patients=len(a), n_PTC_patients=len(b), median_ATC=np.median(a),
                       median_PTC=np.median(b), median_diff=np.median(a) - np.median(b), auc_ATC_gt_PTC=auc, p_wilcoxon=p,
                       rho_patient_pt_TDS=spearmanr(d['pt_median'], d['tds_median']).correlation,
                       rho_cell_pt_TDS=spearmanr(s[PT], s['TDS_sc']).correlation,
                       terminal_states=";".join(f"{s.loc[t, 'condition']}:{s.loc[t, 'epi_v5_annot']}" for t in terms)))
    r_ = t_rows[-1]
    print(f"  seed {seed:2d}: {m.n_obs} cells | patients ATC {len(a)} PTC {len(b)} | median pt ATC {r_['median_ATC']:.3f} PTC "
          f"{r_['median_PTC']:.3f} | AUC {auc:.2f} p {p:.2g} | rho patient {r_['rho_patient_pt_TDS']:.2f} cell "
          f"{r_['rho_cell_pt_TDS']:.2f} | cycling {st.get('Mesenchymal_dediff_cycling', np.nan):.2f} | terminal {r_['terminal_states'] or '-'}",
          flush=True)
    if seed == 0:
        os.makedirs(OUT)
        s[['sample', 'condition', 'epi_v5_annot', 'TDS_sc', PT]].to_csv(f"{OUT}/seed0_cells.csv")

pp = pd.concat(pp_rows, ignore_index=True); tt = pd.DataFrame(t_rows); stt = pd.DataFrame(st_rows)
pp.to_csv(f"{OUT}/per_patient_per_draw.csv", index=False); tt.round(5).to_csv(f"{OUT}/per_draw_tests.csv", index=False)
stt.round(4).to_csv(f"{OUT}/state_pseudotime_per_draw.csv", index_label='seed')
mp = pp.groupby(['sample', 'condition']).agg(pt_mean=('pt_median', 'mean'), pt_min=('pt_median', 'min'),
                                             pt_max=('pt_median', 'max'), draws=('seed', 'nunique'),
                                             tds_median=('tds_median', 'mean')).reset_index()
mp.to_csv(f"{OUT}/patient_mean_pseudotime.csv", index=False)
a = mp.loc[mp['condition'] == 'ATC', 'pt_mean'].values; b = mp.loc[mp['condition'] == 'PTC', 'pt_mean'].values
p_avg, auc_avg = wilcoxon(a, b)
lines = [f"SINGLE CELLS, patient-balanced PTC draws ({N_SEEDS}); unit = patient (median cell pseudotime); two-sided Wilcoxon",
         f"state space: {SPACE}",
         f"start cell {early} ({o.loc[early, 'sample']}); cells per draw {int(tt['n_cells'].iloc[0])}; patients ATC "
         f"{int(tt['n_ATC_patients'].iloc[0])}, PTC {int(tt['n_PTC_patients'].min())}-{int(tt['n_PTC_patients'].max())}",
         f"per draw: ATC later in {int((tt['median_diff'] > 0).sum())}/{N_SEEDS}; p < 0.05 in {int((tt['p_wilcoxon'] < 0.05).sum())}/{N_SEEDS}; "
         f"p median {tt['p_wilcoxon'].median():.2g} (range {tt['p_wilcoxon'].min():.2g}-{tt['p_wilcoxon'].max():.2g}); "
         f"AUC median {tt['auc_ATC_gt_PTC'].median():.2f}",
         f"draw-averaged patient pseudotime: ATC median {np.median(a):.3f} vs PTC {np.median(b):.3f}; Wilcoxon p = {p_avg:.2g}, AUC {auc_avg:.2f}",
         f"Spearman pseudotime ~ TDS: patients median {tt['rho_patient_pt_TDS'].median():.2f}, cells median {tt['rho_cell_pt_TDS'].median():.2f}",
         "median pseudotime by epi_v5 state (median over draws): " +
         ", ".join(f"{k} {v:.2f}" for k, v in stt.median().sort_values().items())]
open(f"{OUT}/summary.txt", 'w').write("\n".join(lines) + "\n")
print("\n[SUMMARY]\n" + "\n".join(lines), flush=True)

pubstyle.apply()
fig, ax = plt.subplots(figsize=(1.9, 2.1))
rng = np.random.default_rng(0)
for i, (cond, colr, lab) in enumerate(DX):
    d = mp[mp['condition'] == cond]
    xj = i + rng.uniform(-0.16, 0.16, len(d))
    ax.vlines(xj, d['pt_min'], d['pt_max'], color=colr, lw=0.4, alpha=0.6, zorder=2)
    ax.scatter(xj, d['pt_mean'], s=9, c=colr, edgecolors='white', linewidths=0.3, zorder=3)
    ax.hlines(np.median(d['pt_mean']), i - 0.28, i + 0.28, color='black', lw=0.9, zorder=4)
ytop = mp['pt_max'].max() + 0.06
ax.plot([1, 1, 2, 2], [ytop - 0.02, ytop, ytop, ytop - 0.02], color='black', lw=0.5)
ax.text(1.5, ytop + 0.01, f"Wilcoxon p = {p_avg:.2g}", ha='center', va='bottom')
ax.set_xticks(range(len(DX)))
ax.set_xticklabels([f"{lab}\n(n = {int((mp['condition'] == c).sum())})" for c, _, lab in DX])
ax.set_xlim(-0.6, len(DX) - 0.4); ax.set_ylim(-0.02, ytop + 0.12)
ax.set_ylabel('Palantir pseudotime per patient (cells)')
fig.savefig(f"{OUT}/patient_pseudotime_by_diagnosis.png", dpi=400); fig.savefig(f"{OUT}/patient_pseudotime_by_diagnosis.pdf")
plt.close(fig)
print(f"[SAVED] {OUT}\n[DONE]", flush=True)
