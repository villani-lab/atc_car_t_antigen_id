"""
Process the 4 ATC 10X Visium samples from GSE250521 (Spatially Resolved Transcriptome
Landscape during Thyroid Cancer Progression). Independent spatial validation of the
CAR-T targets (IL13RA2/TMEM158/MMP14/CD70) + TDS / p-EMT signatures in ATC tissue.

Per sample: assemble AnnData from mtx components + tissue_positions, keep in-tissue spots,
QC-filter, normalize+log1p, score signatures, leiden cluster, spatial scatter plots.
Saves per-sample h5ad + a concatenated object. Run: CPU, brownlab_cpu_env.
"""
import os, gzip, json
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
import scanpy as sc, anndata as ad
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

DATA = "data/revisions/GSE250521_ATC_visium"
PROC = f"{DATA}/processed"; FIG = f"{DATA}/figures"
os.makedirs(PROC, exist_ok=True); os.makedirs(FIG, exist_ok=True)
SAMPLES = ['ATC-1', 'ATC-2', 'ATC-3', 'ATC-4']
TARGETS = ['IL13RA2', 'TMEM158', 'MMP14', 'CD70', 'CD68', 'EPCAM']
TDS_GENES = ['DIO1', 'DIO2', 'DUOX1', 'DUOX2', 'FOXE1', 'GLIS3', 'NKX2-1', 'PAX8',
             'SLC26A4', 'SLC5A5', 'SLC5A8', 'TG', 'THRA', 'THRB', 'TPO', 'TSHR']
PEMT_GENES = ['SERPINE1', 'TGFBI', 'MMP10', 'LAMC2', 'P4HA2', 'PDPN', 'ITGA5', 'LAMA3',
              'CDH13', 'TNC', 'MMP2', 'EMP3', 'INHBA', 'LAMB3', 'VIM']
MIN_COUNTS, MIN_GENES, MIN_CELLS = 500, 250, 3


def load_visium(sample):
    r = f"{DATA}/{sample}/raw"
    M = scipy.io.mmread(f"{r}/matrix.mtx.gz").T.tocsr()               # genes x spots -> spots x genes
    bc = pd.read_csv(f"{r}/barcodes.tsv.gz", header=None)[0].astype(str).values
    ft = pd.read_csv(f"{r}/features.tsv.gz", header=None, sep='\t')
    sym = ft[1].astype(str).values if ft.shape[1] > 1 else ft[0].astype(str).values
    a = ad.AnnData(M)
    a.obs_names = bc; a.var_names = pd.Index(sym); a.var_names_make_unique()
    a.var['gene_id'] = ft[0].astype(str).values
    # spatial positions (headerless 10x v1: barcode,in_tissue,array_row,array_col,pxl_row,pxl_col)
    pos = pd.read_csv(f"{r}/tissue_positions_list.csv.gz", header=None)
    pos.columns = ['barcode', 'in_tissue', 'array_row', 'array_col', 'pxl_row', 'pxl_col'][:pos.shape[1]]
    pos = pos.set_index('barcode').reindex(a.obs_names)
    a.obs['in_tissue'] = pos['in_tissue'].values
    a.obsm['spatial'] = pos[['pxl_col', 'pxl_row']].values.astype(float)   # x=col, y=row
    a.obs['sample'] = sample; a.obs['condition'] = 'ATC'
    a = a[a.obs['in_tissue'] == 1].copy()
    return a


def score(a, name, genes):
    g = [x for x in genes if x in a.var_names]
    sc.tl.score_genes(a, g, score_name=name, use_raw=False)
    return len(g), len(genes)


def spatial_grid(a, sample, cols):
    xy = a.obsm['spatial']; n = len(cols)
    ncol = 4; nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4 * ncol, 3.8 * nrow), squeeze=False)
    for i, c in enumerate(cols):
        ax = axes[i // ncol][i % ncol]
        is_cat = False
        if c in a.obs:
            col = a.obs[c]
            if str(col.dtype) in ('category', 'object'):
                val = pd.Categorical(col.astype(str)).codes.astype(float); is_cat = True
            else:
                val = np.asarray(col.values, dtype=float)
        elif c in a.var_names:
            v = a[:, c].X; val = np.asarray(v.todense()).ravel() if sp.issparse(v) else np.asarray(v).ravel()
        else: ax.set_visible(False); continue
        cmap = 'tab20' if is_cat else ('RdBu_r' if c.endswith('_sc') else 'magma')
        sctr = ax.scatter(xy[:, 0], xy[:, 1], c=val, s=6, cmap=cmap, linewidths=0)
        ax.invert_yaxis(); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([]); ax.set_title(c, fontsize=10)
        fig.colorbar(sctr, ax=ax, shrink=0.7)
    for j in range(n, nrow * ncol): axes[j // ncol][j % ncol].set_visible(False)
    fig.suptitle(f"{sample} (GSE250521 ATC Visium)", y=1.0, fontsize=13)
    fig.tight_layout()
    fig.savefig(f"{FIG}/{sample}_spatial.png", dpi=170, bbox_inches='tight'); plt.close()


objs = []
for s in SAMPLES:
    a = load_visium(s)
    n0 = a.n_obs
    a.var['mt'] = a.var_names.str.startswith('MT-')
    sc.pp.calculate_qc_metrics(a, qc_vars=['mt'], inplace=True, percent_top=None)
    sc.pp.filter_cells(a, min_counts=MIN_COUNTS); sc.pp.filter_cells(a, min_genes=MIN_GENES)
    sc.pp.filter_genes(a, min_cells=MIN_CELLS)
    a.layers['counts'] = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    nt, _ = score(a, 'TDS_sc', TDS_GENES); npe, _ = score(a, 'pEMT_sc', PEMT_GENES)
    sc.pp.highly_variable_genes(a, n_top_genes=2000)
    sc.pp.pca(a, n_comps=30, mask_var='highly_variable')
    sc.pp.neighbors(a, n_neighbors=15); sc.tl.leiden(a, resolution=1.0, flavor='igraph', n_iterations=-1)
    tgt_pct = {g: round(float((a.layers['counts'][:, a.var_names.get_loc(g)] > 0).sum()) / a.n_obs * 100, 1)
               for g in TARGETS if g in a.var_names}
    print(f"[{s}] in-tissue {n0} -> QC {a.n_obs} spots, {a.n_vars} genes | leiden {a.obs['leiden'].nunique()} "
          f"| TDS {nt}/16 pEMT {npe}/15 | %spots+ {tgt_pct}", flush=True)
    a.write_h5ad(f"{PROC}/{s}.h5ad")
    spatial_grid(a, s, ['total_counts', 'leiden'] + TARGETS + ['TDS_sc', 'pEMT_sc'])
    objs.append(a)

# concat (outer join on genes) for a combined object
comb = ad.concat(objs, join='outer', label='batch', keys=SAMPLES, index_unique='-')
comb.write_h5ad(f"{PROC}/ATC_visium_combined.h5ad")
print(f"[COMBINED] {comb.n_obs} spots x {comb.n_vars} genes -> {PROC}/ATC_visium_combined.h5ad", flush=True)
print("[DONE]", flush=True)
