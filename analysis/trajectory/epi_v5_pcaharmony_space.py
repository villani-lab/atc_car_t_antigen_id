"""
R1 Comment 2 — alternative state space for Palantir (PCA + Harmony instead of the scVI latent), single-cell cells only.
Why: the scVI latent was trained on 500 genes picked within each sample (only 3/16 TDS genes; 9 cell-cycle genes), so
loss of thyroid differentiation between patients is barely represented. Palantir's own pipeline is PCA -> diffusion maps
(Setty 2019: top 300 PCs; palantir.utils.run_pca default 300 on HVGs).
Steps (user-approved 2026-11-02: NO cell-cycle regression; Harmony on SAMPLE):
  1. epi_v5 cells minus single-nucleus RM_internal (88,340); X = normalize_total(1e4) + log1p of layers['counts']
  2. HVG pool excludes MT-/metallothionein/MTRNR/ribosomal (house v4 rule) + Tirosh/Seurat cell-cycle genes (CC_EXCLUDE=1);
     seurat_v3 n_top 2000 on counts, batch_key = source (study; batches < 200 cells dropped for HVG only), loess span ladder
  3. scale (max 10) -> PCA 300 comps (arpack, seed 0) -> Harmony on sample (harmonypy defaults) -> obsm X_pca_harmony
Writes a NEW folder <REV>/epi_v5_pcaharmony_sconly/ (refuses if exists): cell_space.h5ad (obs + X_pca, X_pca_harmony),
hvg_genes.csv, pca_variance.csv, pc_diagnostics.csv. Run: CPU, env brownlab_cpu_env (scanpy 1.11.4, scikit-misc, harmonypy 0.0.10).
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
import scanpy as sc, anndata as ad
from scipy.stats import spearmanr

REV = "data/revisions"
V5 = f"{REV}/epithelial_scsn_scvi_v5"
OUT = os.environ.get("SPACE_OUT", f"{REV}/epi_v5_pcaharmony_sconly")
N_HVG = int(os.environ.get("HVG_N", "2000"))
HVG_BATCH = os.environ.get("HVG_BATCH", "source")
HARMONY_KEY = os.environ.get("HARMONY_KEY", "sample")
N_PCS = int(os.environ.get("N_PCS", "300"))
CC_EXCLUDE = os.environ.get("CC_EXCLUDE", "1") == "1"
CC_EXTRA = os.environ.get("CC_EXTRA", "0") == "1"          # 1 = also exclude an extended proliferation list + histone families
EXCLUDE_CELLS = os.environ.get("EXCLUDE_CELLS")            # CSV with a 'barcode' column: cells removed before everything else
MIN_CELLS, SPAN_LADDER = 200, [0.3, 0.5, 0.8, 1.0]
if os.path.exists(OUT):
    sys.exit(f"[REFUSING] {OUT} exists")
os.makedirs(OUT)
TDS = ['DIO1', 'DIO2', 'DUOX1', 'DUOX2', 'FOXE1', 'GLIS3', 'NKX2-1', 'PAX8', 'SLC26A4', 'SLC5A5', 'SLC5A8', 'TG', 'THRA',
       'THRB', 'TPO', 'TSHR']
# Tirosh 2016 / Seurat cc.genes (+ 2019 renames), S then G2M
CC_S = ['MCM5', 'PCNA', 'TYMS', 'FEN1', 'MCM2', 'MCM4', 'RRM1', 'UNG', 'GINS2', 'MCM6', 'CDCA7', 'DTL', 'PRIM1', 'UHRF1',
        'MLF1IP', 'CENPU', 'HELLS', 'RFC2', 'RPA2', 'NASP', 'RAD51AP1', 'GMNN', 'WDR76', 'SLBP', 'CCNE2', 'UBR7', 'POLD3',
        'MSH2', 'ATAD2', 'RAD51', 'RRM2', 'CDC45', 'CDC6', 'EXO1', 'TIPIN', 'DSCC1', 'BLM', 'CASP8AP2', 'USP1', 'CLSPN',
        'POLA1', 'CHAF1B', 'BRIP1', 'E2F8', 'POLR1B', 'MRPL36']
CC_G2M = ['HMGB2', 'CDK1', 'NUSAP1', 'UBE2C', 'BIRC5', 'TPX2', 'TOP2A', 'NDC80', 'CKS2', 'NUF2', 'CKS1B', 'MKI67', 'TMPO',
          'CENPF', 'TACC3', 'FAM64A', 'PIMREG', 'SMC4', 'CCNB2', 'CKAP2L', 'CKAP2', 'AURKB', 'BUB1', 'KIF11', 'ANP32E',
          'TUBB4B', 'GTSE1', 'KIF20B', 'HJURP', 'CDCA3', 'HN1', 'JPT1', 'CDC20', 'TTK', 'CDC25C', 'KIF2C', 'RANGAP1',
          'NCAPD2', 'DLGAP5', 'CDCA2', 'CDCA8', 'ECT2', 'KIF23', 'HMMR', 'AURKA', 'PSRC1', 'ANLN', 'LBR', 'CKAP5',
          'CENPE', 'CTCF', 'NEK2', 'G2E3', 'GAS2L3', 'CBX5', 'CENPA']
# extended proliferation machinery not in the Tirosh lists (37 of these entered the run-2 HVGs) + histone gene families
CC_PLUS = ['CCNB1', 'CCNA2', 'CCNE1', 'CCNF', 'ASPM', 'PCLAF', 'KIAA0101', 'PRC1', 'ZWINT', 'STMN1', 'MAD2L1', 'KIF4A', 'KIF14',
           'KIF15', 'KIF18A', 'KIF18B', 'KIF20A', 'KIF22', 'KIFC1', 'CENPW', 'CENPK', 'CENPM', 'CENPN', 'CDKN3', 'PBK', 'MELK',
           'TK1', 'DHFR', 'MCM3', 'MCM7', 'MCM10', 'CDT1', 'CHEK1', 'E2F1', 'FOXM1', 'MYBL2', 'SPC24', 'SPC25', 'NCAPG', 'NCAPG2',
           'NCAPH', 'NCAPD3', 'SMC2', 'UBE2T', 'UBE2S', 'ORC6', 'GINS1', 'GINS4', 'CDC25A', 'PLK1', 'PLK4', 'SHCBP1', 'DEPDC1',
           'DEPDC1B', 'DIAPH3', 'CDCA4', 'CDCA5', 'ESCO2', 'SGO1', 'SGO2', 'KNSTRN', 'TROAP', 'FAM83D', 'BUB1B', 'OIP5', 'MND1',
           'PTTG1', 'RACGAP1', 'SKA1', 'SKA2', 'SKA3', 'POLE2', 'PKMYT1', 'TUBA1B', 'HMGN2', 'H2AFZ', 'H2AZ1', 'H2AFX', 'H2AX']
HISTONE_RE = r"^(HIST[1-4]H|H1-\d|H2AC\d|H2BC\d|H3C\d|H4C\d)"
print(f"[PARAMS] OUT={OUT} HVG_N={N_HVG} HVG_BATCH={HVG_BATCH} N_PCS={N_PCS} HARMONY_KEY={HARMONY_KEY} "
      f"CC_EXCLUDE={CC_EXCLUDE} CC_EXTRA={CC_EXTRA} | scanpy {sc.__version__}", flush=True)


def eta2(y, g):
    df = pd.DataFrame({'y': y, 'g': np.asarray(g).astype(str)}); mu = df['y'].mean()
    sst = ((df['y'] - mu) ** 2).sum()
    return float(((df.groupby('g')['y'].transform('mean') - mu) ** 2).sum() / sst) if sst > 0 else np.nan


a = sc.read_h5ad(f"{V5}/epithelial_scsn_annotated2.h5ad")
tds = pd.read_csv(f"{V5}/figures/TDS_singlecell_percell.csv", index_col=0)['TDS_sc']
a.obs['TDS_sc'] = tds.reindex(a.obs_names).values
n0 = a.n_obs; a = a[a.obs['source'].astype(str) != 'RM_internal'].copy()
print(f"[FILTER] dropped single-nucleus (RM_internal) cells: {n0} -> {a.n_obs} | {a.obs['condition'].value_counts().to_dict()}", flush=True)
n_excl = 0
if EXCLUDE_CELLS:
    ex = pd.read_csv(EXCLUDE_CELLS)['barcode'].astype(str)
    assert ex.isin(a.obs_names).all(), "exclusion list has cells not in the object"
    n1 = a.n_obs; a = a[~a.obs_names.isin(ex)].copy(); n_excl = n1 - a.n_obs
    print(f"[FILTER] excluded {n_excl} listed cells ({EXCLUDE_CELLS}): {n1} -> {a.n_obs} | "
          f"{a.obs['condition'].value_counts().to_dict()}", flush=True)
C = a.layers['counts']; C = C if sp.issparse(C) else sp.csr_matrix(C)
a.X = C.astype(np.float32).copy()
sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)

g = a.var_names.to_series()
excl_house = (g.str.match(r"^MT-") | g.str.match(r"^MT1[A-Z0-9]") | g.isin(["MT2A", "MT3"]) | g.str.match(r"^MTRNR")
              | (g.str.match(r"^RP[SL]\d") & ~g.str.match(r"^RPS6K")))
excl_cc = g.isin(CC_S + CC_G2M) if CC_EXCLUDE else pd.Series(False, index=g.index)
excl_plus = (g.isin(CC_PLUS) | g.str.match(HISTONE_RE)) & ~excl_cc if CC_EXTRA else pd.Series(False, index=g.index)
excl = excl_house | excl_cc | excl_plus
print(f"[GENEFILTER] excluding {int(excl.sum())} genes (house rule {int(excl_house.sum())}, cell-cycle {int(excl_cc.sum())}, "
      f"extended proliferation + histones {int(excl_plus.sum())})", flush=True)
pool = a[:, ~excl.values].copy()
sizes = pool.obs[HVG_BATCH].value_counts(); keepb = sizes[sizes >= MIN_CELLS].index
print(f"[HVG] batches ({HVG_BATCH}): {sizes.to_dict()} -> keep {len(keepb)}", flush=True)
pool = pool[pool.obs[HVG_BATCH].isin(keepb)].copy()
chosen = None
for span in SPAN_LADDER:
    try:
        sc.pp.highly_variable_genes(pool, n_top_genes=N_HVG, flavor="seurat_v3", layer="counts", batch_key=HVG_BATCH, span=span)
        chosen = span; break
    except Exception as e:
        print(f"[HVG] failed at span={span}: {type(e).__name__}: {e}", flush=True)
if chosen is None:
    sys.exit("[HVG] all spans failed")
hvg = pool.var_names[pool.var['highly_variable']].tolist(); del pool
pd.Series(hvg, name='gene').to_csv(f"{OUT}/hvg_genes.csv", index=False)
print(f"[HVG] {len(hvg)} genes (seurat_v3, batch {HVG_BATCH}, span {chosen})", flush=True)
print(f"[HVG] TDS genes captured: {sum(x in hvg for x in TDS)}/16 -> {[x for x in TDS if x in hvg]}", flush=True)
print(f"[HVG] IL13RA2 in HVGs: {'IL13RA2' in hvg}", flush=True)

b = a[:, hvg].copy()
b.var = pd.DataFrame(index=b.var_names)        # drop the epi_v5 object's old 'highly_variable' flags: scanpy pca would
sc.pp.scale(b, max_value=10)                   # otherwise silently restrict to them (only 254 of the 2000 genes)
sc.tl.pca(b, n_comps=N_PCS, svd_solver='arpack', random_state=0, mask_var=None)
assert b.varm['PCs'].shape[0] == len(hvg), f"PCA used {b.varm['PCs'].shape[0]} genes, expected {len(hvg)}"
vr = b.uns['pca']['variance_ratio']
pd.DataFrame({'PC': np.arange(1, N_PCS + 1), 'variance_ratio': vr, 'cumulative': np.cumsum(vr)}).to_csv(f"{OUT}/pca_variance.csv", index=False)
print(f"[PCA] {N_PCS} comps | cumulative variance PC10 {np.cumsum(vr)[9]:.3f} PC50 {np.cumsum(vr)[49]:.3f} "
      f"PC{N_PCS} {np.cumsum(vr)[-1]:.3f}", flush=True)
import harmonypy                                                    # called directly: harmonypy 2.0 changed Z_corr layout
ho = harmonypy.run_harmony(np.asarray(b.obsm['X_pca']), b.obs, HARMONY_KEY, random_state=0)
Zc = np.asarray(ho.Z_corr); Zc = Zc if Zc.shape[0] == b.n_obs else Zc.T
assert Zc.shape == b.obsm['X_pca'].shape, f"harmony output {Zc.shape} vs X_pca {b.obsm['X_pca'].shape}"
b.obsm['X_pca_harmony'] = Zc
print(f"[HARMONY] harmonypy {harmonypy.__version__ if hasattr(harmonypy, '__version__') else '?'} defaults (theta 2, "
      f"max_iter 10, seed 0)", flush=True)
print(f"[HARMONY] on {HARMONY_KEY} ({b.obs[HARMONY_KEY].nunique()} levels) -> X_pca_harmony {b.obsm['X_pca_harmony'].shape}", flush=True)

rows = []
for key in ['X_pca', 'X_pca_harmony']:
    Z = np.asarray(b.obsm[key])
    for i in range(10):
        rows.append(dict(space=key, PC=i + 1, rho_TDS=round(spearmanr(Z[:, i], b.obs['TDS_sc']).correlation, 3),
                         eta2_sample=round(eta2(Z[:, i], b.obs['sample']), 3), eta2_source=round(eta2(Z[:, i], b.obs['source']), 3),
                         eta2_condition=round(eta2(Z[:, i], b.obs['condition']), 3),
                         eta2_state=round(eta2(Z[:, i], b.obs['epi_v5_annot']), 3)))
pcd = pd.DataFrame(rows); pcd.to_csv(f"{OUT}/pc_diagnostics.csv", index=False)
print("[DIAG] top-10 components:\n", pcd.to_string(index=False), flush=True)

out = ad.AnnData(obs=b.obs[['sample', 'condition', 'source', 'epi_v5_annot', 'TDS_sc']].copy(),
                 obsm={'X_pca': np.asarray(b.obsm['X_pca'], dtype=np.float32),
                       'X_pca_harmony': np.asarray(b.obsm['X_pca_harmony'], dtype=np.float32)})
out.uns['space_params'] = dict(hvg_n=N_HVG, hvg_batch=HVG_BATCH, hvg_span=chosen, n_pcs=N_PCS, harmony_key=HARMONY_KEY,
                               cc_genes_excluded=CC_EXCLUDE, cc_extended_excluded=CC_EXTRA, cell_cycle_regressed=False,
                               cells_excluded=int(n_excl), exclusion_file=str(EXCLUDE_CELLS or ''))
out.write_h5ad(f"{OUT}/cell_space.h5ad")
print(f"[SAVED] {OUT}/cell_space.h5ad ({out.n_obs} cells)\n[DONE]", flush=True)
