"""
PAPER FIGURE: candidate antigens (CD163L1, CD70, IL13RA2, TMEM158, FZD1) + reference genes (TG, TSHR, EPCAM, VCAN, FN1,
PTPRC/CD45, B2M, GAPDH, ACTB) across tumour epithelium and healthy references, one dot per gene x column.
Columns: ATC epithelial cells | PTC epithelial cells | healthy thyroid epithelial cells (our data: all single-cell epithelial
cells of the epi_v5 object, 88,340; single-nucleus healthy libraries left out; nothing else removed — user 2026-11-05) | HTA immune cells (healthy_immune_atlas, all cells pooled) | GTEx whole blood
bulk (healthy_bulk_blood, samples) | HTA all organs (healthy_atlas = non-immune cells of all tissues, pooled).
Units: everything is log1p(counts per 100k) (the HTA objects' X; our cells normalised identically from layers['counts']).
Single-cell columns: dot size = % of cells with expression > 0; colour = mean log-normalised expression, scaled per gene to its
maximum across the five single-cell columns (0 = no expression; min-max scaling would whiten the lowest column). GTEx bulk: last column, fixed-size circles, colour = mean log2(CPM + 1)
over samples on its own green scale (bulk detects nearly every gene, so % > 0 and joint scaling would mislead). REPLOT=1 redraws. Style = paper Fig. 2 dotplots (black-outlined dots, white -> #febd68 ->
#9d0208) in pubstyle (theme_classic, 6 pt). HTA objects are streamed in row chunks (21 GB / 14 GB on disk).
Writes NEW revisions/paper_targets_vs_healthy/ (refuses if exists): dot_table.csv, paper_targets_vs_healthy_dotplot.png/.pdf.
Run: CPU, env atc_seacells.
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
import anndata as ad
import matplotlib; matplotlib.use("Agg")
sys.path.insert(0, "functions")
import pubstyle; FONT = pubstyle.apply()
import matplotlib.pyplot as plt
import matplotlib.colors as mc
from matplotlib.lines import Line2D

B = "data"
REV, HTA = f"{B}/revisions", f"{B}/HTA_build"
OUT = f"{REV}/paper_targets_vs_healthy"
REPLOT = os.environ.get("REPLOT", "0") == "1"           # 1 = redraw from dot_table.csv (cell-level stats not recomputed)
if os.path.exists(OUT) and not REPLOT:
    sys.exit(f"[REFUSING] {OUT} exists")
TARGETS = ['CD163L1', 'CD70', 'IL13RA2', 'TMEM158', 'FZD1']
REFS = ['TG', 'TSHR', 'EPCAM', 'VCAN', 'FN1', 'PTPRC', 'B2M', 'GAPDH', 'ACTB']
GENES = TARGETS + REFS
LABEL = {'PTPRC': 'PTPRC (CD45)'}
COLS = ['ATC', 'PTC', 'Healthy thyroid', 'HTA immune cells', 'HTA all organs', 'GTEx whole blood (bulk)']
CHUNK = 200_000
res = {}                                                             # column -> (pct, mean, n)


def stats_dense(M):
    return 100 * (M > 0).mean(0), M.mean(0), M.shape[0]


if not REPLOT:
    # ---- our epithelial cells
    A = ad.read_h5ad(f"{REV}/epithelial_scsn_scvi_v5/epithelial_scsn_annotated2.h5ad")
    A = A[A.obs['source'].astype(str) != 'RM_internal']                 # single-cell libraries only; nothing else removed
    t = A.obs[['condition', 'sample']].astype(str)
    miss = [g for g in GENES if g not in A.var_names]; assert not miss, f"missing in epi object: {miss}"
    C = A.layers['counts']; C = C if sp.issparse(C) else sp.csr_matrix(C)
    lib = np.asarray(C.sum(1)).ravel()
    E = np.log1p(np.asarray(A[:, GENES].layers['counts'].todense() if sp.issparse(A[:, GENES].layers['counts'])
                            else A[:, GENES].layers['counts']) / lib[:, None] * 1e5)
    del A, C
    for cond, col in [('ATC', 'ATC'), ('PTC', 'PTC'), ('healthy', 'Healthy thyroid')]:
        k = (t['condition'] == cond).values
        res[col] = stats_dense(E[k]); print(f"[EPI] {col}: {k.sum()} cells, {t.loc[k, 'sample'].nunique()} patients", flush=True)


    # ---- HTA objects (streamed) and GTEx bulk
    def stream(path, label):
        H = ad.read_h5ad(path, backed='r')
        vn = pd.Index(H.var_names.astype(str))
        miss_ = [g for g in GENES if g not in vn]
        gi = [vn.get_loc(g) for g in GENES if g in vn]
        s = np.zeros(len(gi)); nz = np.zeros(len(gi)); n = H.n_obs
        for a in range(0, n, CHUNK):
            X = H.X[a:min(a + CHUNK, n)]
            X = X[:, gi]; X = X.toarray() if sp.issparse(X) else np.asarray(X)
            s += X.sum(0); nz += (X > 0).sum(0)
        H.file.close()
        pct = pd.Series(100 * nz / n, index=[g for g in GENES if g in vn]).reindex(GENES)
        mean = pd.Series(s / n, index=[g for g in GENES if g in vn]).reindex(GENES)
        print(f"[{label}] {n:,} rows | missing genes {miss_}", flush=True)
        return pct.values, mean.values, n


    res['HTA immune cells'] = stream(f"{HTA}/healthy_immune_atlas.h5ad", 'HTA immune')
    res['GTEx whole blood (bulk)'] = stream(f"{HTA}/healthy_bulk_blood.h5ad", 'GTEx blood')
    res['HTA all organs'] = stream(f"{HTA}/healthy_atlas.h5ad", 'HTA all organs')

    # ---- table
    rows = []
    for col in COLS:
        pct, mean, n = res[col]
        for g, p_, m_ in zip(GENES, pct, mean):
            rows.append(dict(column=col, n=n, gene=g, pct_expressing=p_, mean_lognorm=m_))
    T = pd.DataFrame(rows)
    T['scaled'] = T.groupby('gene')['mean_lognorm'].transform(lambda v: (v - v.min()) / (v.max() - v.min() + 1e-12))
    os.makedirs(OUT)
    T.round(4).to_csv(f"{OUT}/dot_table.csv", index=False)
    print(T.pivot(index='gene', columns='column', values='pct_expressing').reindex(index=GENES, columns=COLS).round(1).to_string(),
          flush=True)

else:
    T = pd.read_csv(f"{OUT}/dot_table.csv")

# ---- GTEx whole-blood bulk on its own scale (bulk detects nearly every gene; % > 0 and single-cell-style scaling mislead)
Hb = ad.read_h5ad(f"{HTA}/healthy_bulk_blood.h5ad")
vnb = np.asarray(Hb.var_names.astype(str))                           # GTEx symbols are not unique -> select by position
dup = {g: int((vnb == g).sum()) for g in GENES if (vnb == g).sum() != 1}
assert all(v > 0 for v in dup.values()), f"genes missing from GTEx bulk: {[g for g, v in dup.items() if v == 0]}"
print(f"[GTEx bulk] genes with >1 row (first row used): {dup}", flush=True)
Xb = Hb.X[:, [int(np.where(vnb == g)[0][0]) for g in GENES]]; Xb = Xb.toarray() if sp.issparse(Xb) else np.asarray(Xb)
cpm = np.expm1(Xb) * 10                                               # X = log1p(counts per 1e5) -> CPM
G = pd.DataFrame({'gene': GENES, 'mean_log2_cpm': np.log2(cpm + 1).mean(0), 'median_cpm': np.median(cpm, 0),
                  'pct_samples_cpm_ge1': 100 * (cpm >= 1).mean(0), 'n_samples': Hb.n_obs})
del Hb
G.round(3).to_csv(f"{OUT}/gtex_whole_blood_bulk_table.csv", index=False)
print("[GTEx bulk] median CPM: " + ", ".join(f"{g} {v:.1f}" for g, v in zip(G['gene'], G['median_cpm'])), flush=True)
BULK = 'GTEx whole blood (bulk)'
SC = [c for c in COLS if c != BULK]
T = T[T['column'].isin(SC)].copy()
T['scaled'] = T.groupby('gene')['mean_lognorm'].transform(lambda v: v / (v.max() + 1e-12))   # 0..max (0 = no expression);
                                                    # min-max would force the lowest column white even where clearly expressed

# ---- figure
import matplotlib.transforms as mtransforms
CMAP = mc.LinearSegmentedColormap.from_list('wor', ['#ffffff', '#febd68', '#9d0208'])
GREEN = mc.LinearSegmentedColormap.from_list('wgreen', ['#ffffff', '#74c476', '#00441b'])
gmax = float(np.ceil(G['mean_log2_cpm'].max()))
xpos = {c: i + (0.6 if i >= 3 else 0) + (0.4 if i >= 5 else 0) for i, c in enumerate(COLS)}   # gaps: ours | atlases | bulk
ypos = {g: -(i + (0.6 if i >= len(TARGETS) else 0)) for i, g in enumerate(GENES)}  # gap: antigens | references


def size(p):
    return 1 + 0.55 * p                                                         # points^2, 0-100 % -> 1-56


fig = plt.figure(figsize=(3.7, 4.0))
ax = fig.add_axes([0.33, 0.22, 0.43, 0.64])
for _, r in T.iterrows():
    ax.scatter(xpos[r['column']], ypos[r['gene']], s=size(r['pct_expressing']), c=[CMAP(r['scaled'])], edgecolors='black',
               linewidths=0.35, zorder=3)
for _, r in G.iterrows():
    ax.scatter(xpos[BULK], ypos[r['gene']], s=22, marker='o', c=[GREEN(r['mean_log2_cpm'] / gmax)], edgecolors='black',
               linewidths=0.35, zorder=3)                              # fixed size: bulk has no per-cell detection
ax.set_xticks([xpos[c] for c in COLS]); ax.set_xticklabels(COLS, rotation=45, ha='right', rotation_mode='anchor')
ax.set_yticks([ypos[g] for g in GENES]); ax.set_yticklabels([LABEL.get(g, g) for g in GENES], fontstyle='italic')
ax.set_xlim(-0.6, max(xpos.values()) + 0.6); ax.set_ylim(min(ypos.values()) - 0.6, 0.6)
ax.tick_params(axis='both', length=2)
hx = mtransforms.blended_transform_factory(ax.transData, ax.transAxes)
ax.text(xpos['PTC'], 1.02, 'Tumour and\nhealthy thyroid', transform=hx, ha='center', va='bottom')
ax.text(np.mean([xpos[c] for c in COLS[3:]]), 1.02, 'Healthy tissue\nreferences', transform=hx, ha='center', va='bottom')
fy = mtransforms.blended_transform_factory(fig.transFigure, ax.transData)
fig.text(0.03, (ypos[TARGETS[0]] + ypos[TARGETS[-1]]) / 2, 'Candidate antigens', transform=fy, rotation=90, ha='center',
         va='center', fontweight='bold')
fig.text(0.03, (ypos[REFS[0]] + ypos[REFS[-1]]) / 2, 'Reference genes', transform=fy, rotation=90, ha='center', va='center',
         fontweight='bold')
cax = fig.add_axes([0.82, 0.70, 0.022, 0.15])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=mc.Normalize(0, 1), cmap=CMAP), cax=cax, ticks=[0, 1])
cb.set_label('Mean expression\n(fraction of gene max)', labelpad=2); cb.outline.set_linewidth(0.4); cb.ax.tick_params(length=1.5, width=0.4)
hs = [Line2D([0], [0], marker='o', ls='', markerfacecolor='white', markeredgecolor='black', markeredgewidth=0.35,
             markersize=np.sqrt(size(p)), label=f"{p}%") for p in (10, 50, 90)]
fig.legend(handles=hs, title='% cells\nexpressing', loc='upper left', bbox_to_anchor=(0.79, 0.64), frameon=False,
           labelspacing=0.9, handletextpad=0.4, alignment='left')
cax2 = fig.add_axes([0.82, 0.24, 0.022, 0.13])
cb2 = fig.colorbar(plt.cm.ScalarMappable(norm=mc.Normalize(0, gmax), cmap=GREEN), cax=cax2, ticks=[0, gmax / 2, gmax])
cb2.set_label('GTEx whole blood (bulk)\nlog2(CPM + 1); fixed size', labelpad=2); cb2.outline.set_linewidth(0.4)
cb2.ax.tick_params(length=1.5, width=0.4)
fig.savefig(f"{OUT}/paper_targets_vs_healthy_dotplot.png", dpi=400)
fig.savefig(f"{OUT}/paper_targets_vs_healthy_dotplot.pdf"); plt.close(fig)
print(f"[SAVED] {OUT} | font {FONT}\n[DONE]", flush=True)
