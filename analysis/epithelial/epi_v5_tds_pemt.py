"""
TDS + p-EMT scores on annotated epi_v5 (per cell type = epi_v5_annot).
For each score, two ways (as in v4):
  (A) PSEUDOBULK per (cell_type x sample): sum counts -> log2 CPM -> median-center
      each gene across pseudobulks -> mean = <score>_pb  (dropout-robust)
  (B) SINGLE-CELL sc.tl.score_genes -> per-cell <score>_sc  (depth-matched bg)
Panels per score: UMAP, violin by cell type, sample x cell_type heatmap (pb + sc),
condition boxplot, and the composition dotplot (size=%composition, color=score).
  TDS  = 16-gene TCGA/Landa thyroid differentiation panel
  pEMT = Puram HNSCC partial-EMT signature (from the provided gene list)
Run: CPU, brownlab_cpu_env.
"""
import os
import numpy as np, pandas as pd
import scipy.sparse as sp
import scanpy as sc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

OUT = "data/revisions/epithelial_scsn_scvi_v5"
FIG = f"{OUT}/figures"; os.makedirs(FIG, exist_ok=True)
CELLTYPE, SAMPLE, COND = "epi_v5_annot", "sample", "condition"
CT_ORDER = ['Thyrocytes', 'Squamous_transdiff', 'ISG_high', 'Mesenchymal_dediff', 'Mesenchymal_dediff_cycling']
COND_ORDER = {'healthy': 0, 'PTC': 1, 'ATC': 2}
COND_PAL = {'healthy': '#4daf4a', 'PTC': '#377eb8', 'ATC': '#e41a1c'}
MIN_CELLS = 10
TDS_GENES = ['DIO1', 'DIO2', 'DUOX1', 'DUOX2', 'FOXE1', 'GLIS3', 'NKX2-1', 'PAX8',
             'SLC26A4', 'SLC5A5', 'SLC5A8', 'TG', 'THRA', 'THRB', 'TPO', 'TSHR']
PEMT_GENES = ['SERPINE1', 'TGFBI', 'MMP10', 'LAMC2', 'P4HA2', 'PDPN', 'ITGA5', 'LAMA3',
              'CDH13', 'TNC', 'MMP2', 'EMP3', 'INHBA', 'LAMB3', 'VIM']
SCORES = {'TDS': TDS_GENES, 'pEMT': PEMT_GENES}

print(f"[LOAD] {OUT}/epithelial_scsn_annotated2.h5ad", flush=True)
data = sc.read_h5ad(f"{OUT}/epithelial_scsn_annotated2.h5ad")
data.obs[CELLTYPE] = data.obs[CELLTYPE].cat.reorder_categories(
    [c for c in CT_ORDER if c in data.obs[CELLTYPE].cat.categories])
counts = data.layers['counts']
if not sp.issparse(counts): counts = sp.csr_matrix(counts)
s2c = data.obs.groupby(SAMPLE, observed=True)[COND].first()

# group index for pseudobulk (cell_type x sample)
grp = (data.obs[CELLTYPE].astype(str) + '||' + data.obs[SAMPLE].astype(str))
cats = pd.Categorical(grp)
ind = sp.csr_matrix((np.ones(len(cats)), (np.arange(len(cats)), cats.codes)),
                    shape=(len(cats), len(cats.categories)))
pb_counts = np.asarray((ind.T @ counts).todense())
lib = pb_counts.sum(1, keepdims=True)
logcpm = np.log2(pb_counts / np.maximum(lib, 1) * 1e6 + 1)
n_per_grp = np.asarray(ind.sum(0)).ravel()


def compute(name, genes):
    genes = [g for g in genes if g in data.var_names]
    print(f"[{name}] {len(genes)} genes present", flush=True)
    gidx = [data.var_names.get_loc(g) for g in genes]
    M = logcpm[:, gidx]
    pbdf = pd.DataFrame({'group': cats.categories,
                         f'{name}_pb': (M - np.median(M, axis=0)).mean(1), 'n_cells': n_per_grp})
    pbdf[[CELLTYPE, SAMPLE]] = pbdf['group'].str.split('||', expand=True, regex=False)
    pbdf[COND] = pbdf[SAMPLE].map(s2c)
    pbdf.to_csv(f"{FIG}/{name}_pseudobulk_celltype_sample.csv", index=False)
    sc.tl.score_genes(data, genes, score_name=f'{name}_sc', use_raw=False)
    data.obs[[CELLTYPE, SAMPLE, COND, f'{name}_sc']].to_csv(f"{FIG}/{name}_singlecell_percell.csv")
    print(f"[{name}] sc mean per cell type:\n",
          data.obs.groupby(CELLTYPE, observed=True)[f'{name}_sc'].mean().reindex(CT_ORDER).round(3).to_string(), flush=True)
    return pbdf


def sample_ct_heatmap(df, value, fname, title):
    d = df.copy()
    d.loc[d['n_cells'] < MIN_CELLS, value] = np.nan
    mat = d.pivot_table(index=SAMPLE, columns=CELLTYPE, values=value, aggfunc='first')
    mat = mat.reindex(columns=[c for c in CT_ORDER if c in mat.columns])
    cond = df.groupby(SAMPLE, observed=True)[COND].first()
    order = cond.map(COND_ORDER).sort_values().index
    mat = mat.reindex(order)
    row_colors = cond.reindex(mat.index).map(COND_PAL)
    cm = sns.clustermap(mat, row_cluster=False, col_cluster=False, row_colors=row_colors,
                        cmap='RdBu_r', center=0, linewidths=0.3,
                        figsize=(6, max(5, 0.24 * len(mat))), cbar_kws={'label': value}, mask=mat.isna())
    cm.ax_heatmap.set_xticklabels(cm.ax_heatmap.get_xticklabels(), rotation=45, ha='right')
    cm.ax_heatmap.set_ylabel(''); cm.figure.suptitle(title, y=1.01)
    cm.ax_heatmap.legend(handles=[Patch(facecolor=c, label=k) for k, c in COND_PAL.items()],
                         title='condition', bbox_to_anchor=(1.5, 1), loc='upper left')
    cm.savefig(f"{FIG}/{fname}.png", dpi=200); cm.savefig(f"{FIG}/{fname}.pdf"); plt.close()


def composition_dotplot(pbdf, scmean, name):
    df = pbdf.merge(scmean[[CELLTYPE, SAMPLE, f'{name}_sc']], on=[CELLTYPE, SAMPLE], how='left')
    df['pct'] = df['n_cells'] / df.groupby(SAMPLE)['n_cells'].transform('sum') * 100
    samp_mean = data.obs.groupby(SAMPLE, observed=True)[f'{name}_sc'].mean()
    smeta = df.groupby(SAMPLE).agg(condition=(COND, 'first')).reset_index()
    smeta['_co'] = smeta['condition'].map(COND_ORDER); smeta['_ord'] = smeta[SAMPLE].map(samp_mean)
    smeta = smeta.sort_values(['_co', '_ord'], ascending=[True, False])
    samples = smeta[SAMPLE].tolist()
    y_of = {s: i for i, s in enumerate(samples)}; x_of = {c: i for i, c in enumerate(CT_ORDER)}
    d = df.dropna(subset=[f'{name}_sc']).copy()
    vmax = np.nanpercentile(np.abs(d[f'{name}_sc']), 98)
    fig, ax = plt.subplots(figsize=(6.2, max(6, 0.26 * len(samples))))
    sctr = ax.scatter(d[CELLTYPE].map(x_of), d[SAMPLE].map(y_of), s=d['pct'] * 6, c=d[f'{name}_sc'],
                      cmap='RdBu_r', vmin=-vmax, vmax=vmax, edgecolors='grey', linewidths=0.3)
    ax.set_xticks(range(len(CT_ORDER))); ax.set_xticklabels(CT_ORDER, rotation=40, ha='right')
    ax.set_yticks(range(len(samples))); ax.set_yticklabels(samples, fontsize=7)
    ax.set_ylim(-1, len(samples)); ax.set_xlim(-0.6, len(CT_ORDER) - 0.4); ax.invert_yaxis()
    ax.set_title(f'Single-cell {name} (color) x % composition (size)')
    cond_of = smeta.set_index(SAMPLE)['condition']
    for t in ax.get_yticklabels(): t.set_color(COND_PAL.get(cond_of.get(t.get_text(), ''), 'black'))
    co = [COND_ORDER[cond_of[s]] for s in samples]
    for i in range(1, len(samples)):
        if co[i] != co[i - 1]: ax.axhline(i - 0.5, color='k', lw=0.6, ls='--')
    fig.colorbar(sctr, ax=ax, shrink=0.4, label=name, pad=0.02)
    size_leg = [Line2D([0], [0], marker='o', ls='', color='grey', markerfacecolor='lightgrey',
                       markersize=np.sqrt(p * 6), label=f'{p}%') for p in [5, 25, 50, 100]]
    cond_leg = [Line2D([0], [0], marker='s', ls='', color=c, label=k) for k, c in COND_PAL.items()]
    ax.legend(handles=size_leg + cond_leg, title='% of sample / condition',
              bbox_to_anchor=(1.28, 1), loc='upper left', labelspacing=1.1, frameon=False)
    plt.tight_layout()
    fig.savefig(f"{FIG}/{name}_sc_composition_dotplot.png", dpi=200, bbox_inches='tight')
    fig.savefig(f"{FIG}/{name}_sc_composition_dotplot.pdf", bbox_inches='tight'); plt.close()


for name, genes in SCORES.items():
    pbdf = compute(name, genes)
    sc.pl.umap(data, color=f'{name}_sc', color_map='RdBu_r', vcenter=0, size=3,
               title=f'Single-cell {name} (score_genes)', show=False)
    plt.savefig(f"{FIG}/{name}_sc_umap.png", dpi=200, bbox_inches='tight'); plt.close()
    sc.pl.violin(data, f'{name}_sc', groupby=CELLTYPE, rotation=90, show=False)
    plt.savefig(f"{FIG}/{name}_sc_violin.png", dpi=200, bbox_inches='tight'); plt.close()
    sample_ct_heatmap(pbdf, f'{name}_pb', f'{name}_pb_sample_celltype_heatmap', f'Pseudobulk {name} (cell type x sample)')
    scmean = data.obs.groupby([CELLTYPE, SAMPLE], observed=True).agg(
        **{f'{name}_sc': (f'{name}_sc', 'mean'), 'n_cells': (f'{name}_sc', 'size')}).reset_index()
    scmean[COND] = scmean[SAMPLE].map(s2c)
    sample_ct_heatmap(scmean, f'{name}_sc', f'{name}_sc_sample_celltype_heatmap', f'Single-cell {name} (per-patient mean)')
    composition_dotplot(pbdf, scmean, name)
    print(f"[{name}] plots saved", flush=True)

# TDS vs pEMT per cell type (single-cell means) — the differentiation<->EMT axis
summary = data.obs.groupby(CELLTYPE, observed=True)[['TDS_sc', 'pEMT_sc']].mean().reindex(CT_ORDER)
print("\n[SUMMARY] single-cell TDS vs pEMT per cell type:\n", summary.round(3).to_string(), flush=True)
summary.to_csv(f"{FIG}/TDS_pEMT_celltype_means.csv")
print(f"[SAVED] all TDS + pEMT plots in {FIG}\n[DONE]", flush=True)
