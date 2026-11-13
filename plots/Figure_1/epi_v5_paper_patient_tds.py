"""
PAPER FIGURE: thyroid differentiation score (TDS) per patient by diagnosis, run-6 cell set (single-cell libraries, 62 ATC09
mucosal cells excluded; 88,278 epithelial cells, 7 healthy / 25 PTC / 13 ATC patients).
TDS per patient (primary, plotted) = TCGA-style pseudobulk: raw counts of all the patient's epithelial cells summed,
log2(CPM + 1) of the 16 TDS genes, each gene median-centred across the 45 patients, then averaged (as in
epithelial_v4_tds_pb_vs_sc.py). Check (not plotted): median of the per-cell TDS_sc (score_genes; Fig. 1D score).
Stats (unit = patient): Kruskal-Wallis across the three groups; pairwise two-sided Wilcoxon rank-sum, Holm-adjusted (3 tests).
Diagnosis colours from the manuscript (Healthy #13a89e, PTC #9f435b, ATC #d66340). pubstyle (theme_classic, 6 pt).
Writes NEW <RUN_DIR>/patient_TDS/ (refuses if exists): patient_TDS.csv, stats.txt, paper_patient_TDS.png/.pdf.
Run: CPU, env atc_seacells.
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
import anndata as ad
from scipy.stats import mannwhitneyu, kruskal
import matplotlib; matplotlib.use("Agg")
sys.path.insert(0, "functions")
import pubstyle; FONT = pubstyle.apply()
import matplotlib.pyplot as plt

REV = "data/revisions"
RD = os.environ.get("RUN_DIR", f"{REV}/palantir_metacell/6_cells_noCCplus_clean")
OUT = f"{RD}/patient_TDS"
if os.path.exists(OUT):
    sys.exit(f"[REFUSING] {OUT} exists")
TDS = ['DIO1', 'DIO2', 'DUOX1', 'DUOX2', 'FOXE1', 'GLIS3', 'NKX2-1', 'PAX8', 'SLC26A4', 'SLC5A5', 'SLC5A8', 'TG', 'THRA', 'THRB',
       'TPO', 'TSHR']
DX = [('healthy', '#13a89e', 'Healthy'), ('PTC', '#9f435b', 'PTC'), ('ATC', '#d66340', 'ATC')]

t = pd.read_csv(f"{RD}/forceatlas_projected_all_ptc/all_cells_fa_coordinates.csv", index_col=0)
A = ad.read_h5ad(f"{REV}/epithelial_scsn_scvi_v5/epithelial_scsn_annotated2.h5ad")
A = A[t.index]
C = A.layers['counts']; C = C if sp.issparse(C) else sp.csr_matrix(C)
genes = [g for g in TDS if g in A.var_names]
assert len(genes) == 16, f"TDS genes present: {len(genes)}"
gi = [A.var_names.get_loc(g) for g in genes]
samples = t['sample'].astype(str).values
cats = pd.Categorical(samples)
ind = sp.csr_matrix((np.ones(len(t)), (cats.codes, np.arange(len(t)))), shape=(len(cats.categories), len(t)))
S = ind @ C                                                           # patients x genes, summed counts
lib = np.asarray(S.sum(1)).ravel()
cpm = np.log2(np.asarray(S[:, gi].todense()) / lib[:, None] * 1e6 + 1)
tds_pb = (cpm - np.median(cpm, axis=0)).mean(1)
del A, C, S
p = pd.DataFrame({'sample': cats.categories, 'TDS_pseudobulk': tds_pb}).set_index('sample')
g = t.groupby('sample')
p['condition'] = g['condition'].first(); p['n_cells'] = g.size(); p['TDS_sc_median'] = g['TDS_sc'].median()
os.makedirs(OUT)
p.to_csv(f"{OUT}/patient_TDS.csv")

lines = [f"Unit = patient. Cells: run-6 set ({len(t):,} epithelial cells). Patients: " +
         ", ".join(f"{lab} {int((p['condition'] == c).sum())}" for c, _, lab in DX)]
res = {}
for col, name in [('TDS_pseudobulk', 'pseudobulk TDS (plotted)'), ('TDS_sc_median', 'median per-cell TDS (check)')]:
    grp = {c: p.loc[p['condition'] == c, col].values for c, _, _ in DX}
    kw = kruskal(*grp.values())
    pairs = [('healthy', 'PTC'), ('PTC', 'ATC'), ('healthy', 'ATC')]
    raw = [mannwhitneyu(grp[a], grp[b], alternative='two-sided').pvalue for a, b in pairs]
    o = np.argsort(raw); adj = np.empty(3); run = 0
    for rank, i in enumerate(o):                                      # Holm step-down
        run = max(run, min(1.0, raw[i] * (3 - rank))); adj[i] = run
    res[col] = (kw, pairs, raw, adj)
    lines.append(f"\n{name}: medians " + ", ".join(f"{lab} {np.median(grp[c]):.2f}" for c, _, lab in DX) +
                 f" | Kruskal-Wallis p = {kw.pvalue:.2g}")
    for (a, b), r_, a_ in zip(pairs, raw, adj):
        lines.append(f"  {a} vs {b}: Wilcoxon p = {r_:.2g}, Holm-adjusted p = {a_:.2g}")
open(f"{OUT}/stats.txt", 'w').write("\n".join(lines) + "\n")
print("\n".join(lines), flush=True)

# ---- figure (pseudobulk TDS)
col = 'TDS_pseudobulk'; kw, pairs, raw, adj = res[col]
fig, ax = plt.subplots(figsize=(1.9, 2.3))
rng = np.random.default_rng(0)
for i, (c, colr, lab) in enumerate(DX):
    v = p.loc[p['condition'] == c, col].values
    ax.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=10, c=colr, edgecolors='white', linewidths=0.3, zorder=3)
    ax.hlines(np.median(v), i - 0.28, i + 0.28, color='black', lw=0.9, zorder=4)
ymax, ymin = p[col].max(), p[col].min(); step = 0.11 * (ymax - ymin)
pos = {'healthy': 0, 'PTC': 1, 'ATC': 2}


def fmt(x):
    return f"p = {x:.2g}" if x >= 1e-3 else f"p = {x:.1e}"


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
fig.savefig(f"{OUT}/paper_patient_TDS.png", dpi=400); fig.savefig(f"{OUT}/paper_patient_TDS.pdf"); plt.close(fig)
print(f"[SAVED] {OUT} | font {FONT}\n[DONE]", flush=True)
