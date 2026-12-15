"""
Trajectory step 2: Palantir pseudotime on patient-balanced subsamples and the patient-level test. Run from the repository
root:  python analysis/trajectory/2_palantir_patient_test.py
For each of 20 subsamples: all ATC and healthy cells, plus PTC cells drawn evenly across PTC patients down to the ATC cell
count (round-robin over patients in random order). Palantir: diffusion map on X_pca_harmony (10 components, knn 30),
multiscale space (10 eigenvectors), pseudotime with 1,200 waypoints. Start = the healthy thyrocyte with the highest TDS
averaged over its 30 nearest healthy-thyrocyte neighbours (the same cell in every subsample).
Unit = patient (median pseudotime of its cells). Per subsample and on pseudotime averaged over subsamples: ATC vs PTC
two-sided Wilcoxon rank-sum test; Spearman correlation of pseudotime with TDS.
Writes data/trajectory/palantir/: seed0_cells.csv (subsample 0, used for the ForceAtlas2 layout), per_patient_per_draw.csv,
per_draw_tests.csv, state_pseudotime_per_draw.csv, patient_mean_pseudotime.csv, summary.txt.
"""
import os
import numpy as np, pandas as pd
import anndata as ad
import palantir
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.neighbors import NearestNeighbors

SPACE = "data/trajectory/state_space/cell_space.h5ad"
OUT = "data/trajectory/palantir"
REP = "X_pca_harmony"
N_SEEDS = 20
NJOBS = 8
PT = 'palantir_pseudotime'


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
for c in ['sample', 'condition', 'annotation']:
    o[c] = o[c].astype(str)
n_atc = int((o['condition'] == 'ATC').sum())
print(f"[LOAD] {A.n_obs} cells | {o['condition'].value_counts().to_dict()}", flush=True)

# start cell: neighbourhood-averaged TDS among healthy thyrocytes (same cell in every draw)
ht = np.where((o['condition'] == 'healthy') & (o['annotation'] == 'Thyrocytes'))[0]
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
    d = s.groupby('sample', observed=True).agg(condition=('condition', 'first'), n_cells=(PT, 'size'),
                                              pt_median=(PT, 'median'), tds_median=('TDS_sc', 'median')).reset_index()
    d['seed'] = seed; pp_rows.append(d)
    st = s.groupby('annotation', observed=True)[PT].median(); st_rows.append(st.rename(seed))
    a = d.loc[d['condition'] == 'ATC', 'pt_median'].values; b = d.loc[d['condition'] == 'PTC', 'pt_median'].values
    p, auc = wilcoxon(a, b)
    t_rows.append(dict(seed=seed, n_cells=m.n_obs, n_ATC_patients=len(a), n_PTC_patients=len(b), median_ATC=np.median(a),
                       median_PTC=np.median(b), median_diff=np.median(a) - np.median(b), auc_ATC_gt_PTC=auc, p_wilcoxon=p,
                       rho_patient_pt_TDS=spearmanr(d['pt_median'], d['tds_median']).correlation,
                       rho_cell_pt_TDS=spearmanr(s[PT], s['TDS_sc']).correlation))
    print(f"  subsample {seed:2d}: {m.n_obs} cells | ATC vs PTC patients: AUC {auc:.2f}, p {p:.2g}", flush=True)
    if seed == 0:
        os.makedirs(OUT, exist_ok=True)
        s[['sample', 'condition', 'annotation', 'TDS_sc', PT]].to_csv(f"{OUT}/seed0_cells.csv")

pp = pd.concat(pp_rows, ignore_index=True); tt = pd.DataFrame(t_rows); stt = pd.DataFrame(st_rows)
pp.to_csv(f"{OUT}/per_patient_per_draw.csv", index=False); tt.round(5).to_csv(f"{OUT}/per_draw_tests.csv", index=False)
stt.round(4).to_csv(f"{OUT}/state_pseudotime_per_draw.csv", index_label='seed')
mp = pp.groupby(['sample', 'condition']).agg(pt_mean=('pt_median', 'mean'), pt_min=('pt_median', 'min'),
                                             pt_max=('pt_median', 'max'), draws=('seed', 'nunique'),
                                             tds_median=('tds_median', 'mean')).reset_index()
mp.to_csv(f"{OUT}/patient_mean_pseudotime.csv", index=False)
a = mp.loc[mp['condition'] == 'ATC', 'pt_mean'].values; b = mp.loc[mp['condition'] == 'PTC', 'pt_mean'].values
p_avg, auc_avg = wilcoxon(a, b)
lines = [f"Patient-balanced subsamples ({N_SEEDS}); unit = patient (median cell pseudotime); two-sided Wilcoxon rank-sum",
         f"start cell {early} ({o.loc[early, 'sample']}); cells per draw {int(tt['n_cells'].iloc[0])}; patients ATC "
         f"{int(tt['n_ATC_patients'].iloc[0])}, PTC {int(tt['n_PTC_patients'].min())}-{int(tt['n_PTC_patients'].max())}",
         f"per draw: ATC later in {int((tt['median_diff'] > 0).sum())}/{N_SEEDS}; p < 0.05 in {int((tt['p_wilcoxon'] < 0.05).sum())}/{N_SEEDS}; "
         f"p median {tt['p_wilcoxon'].median():.2g} (range {tt['p_wilcoxon'].min():.2g}-{tt['p_wilcoxon'].max():.2g}); "
         f"AUC median {tt['auc_ATC_gt_PTC'].median():.2f}",
         f"draw-averaged patient pseudotime: ATC median {np.median(a):.3f} vs PTC {np.median(b):.3f}; Wilcoxon p = {p_avg:.2g}, AUC {auc_avg:.2f}",
         f"Spearman pseudotime ~ TDS: patients median {tt['rho_patient_pt_TDS'].median():.2f}, cells median {tt['rho_cell_pt_TDS'].median():.2f}",
         "median pseudotime by epithelial subset (median over draws): " +
         ", ".join(f"{k} {v:.2f}" for k, v in stt.median().sort_values().items())]
open(f"{OUT}/summary.txt", 'w').write("\n".join(lines) + "\n")
print("\n[SUMMARY]\n" + "\n".join(lines), flush=True)

print(f"[SAVED] {OUT}", flush=True)
