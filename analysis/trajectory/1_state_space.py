"""
Trajectory step 1: state space for Palantir. Run from the repository root:
    python analysis/trajectory/1_state_space.py
Cells: epithelial cells from single-cell libraries (single-nucleus libraries, available for healthy donors only, are
excluded), minus the cells listed in analysis/trajectory/excluded_cells.csv.
  1. X = normalize_total(1e4) + log1p of the raw counts.
  2. 2,000 highly variable genes (seurat_v3, batch = study), excluding mitochondrial, ribosomal, metallothionein,
     cell-cycle, extended proliferation and histone genes (list: analysis/trajectory/hvg_excluded_genes.csv).
  3. Scale (max 10) -> PCA 300 components -> Harmony on sample -> obsm['X_pca_harmony'].
Writes data/trajectory/state_space/cell_space.h5ad and hvg_genes.csv.
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
import scanpy as sc, anndata as ad
import harmonypy

EPI = "data/epithelial_cells.h5ad"
TDS_CSV = "data/scores/TDS_per_cell.csv"
EXCLUDE_CELLS = "analysis/trajectory/excluded_cells.csv"
OUT = "data/trajectory/state_space"
N_HVG, HVG_BATCH, HARMONY_KEY, N_PCS = 2000, "source", "sample", 300
MIN_CELLS, SPAN_LADDER = 200, [0.3, 0.5, 0.8, 1.0]
os.makedirs(OUT, exist_ok=True)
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
# extended proliferation genes not in the Tirosh lists + histone gene families
CC_PLUS = ['CCNB1', 'CCNA2', 'CCNE1', 'CCNF', 'ASPM', 'PCLAF', 'KIAA0101', 'PRC1', 'ZWINT', 'STMN1', 'MAD2L1', 'KIF4A', 'KIF14',
           'KIF15', 'KIF18A', 'KIF18B', 'KIF20A', 'KIF22', 'KIFC1', 'CENPW', 'CENPK', 'CENPM', 'CENPN', 'CDKN3', 'PBK', 'MELK',
           'TK1', 'DHFR', 'MCM3', 'MCM7', 'MCM10', 'CDT1', 'CHEK1', 'E2F1', 'FOXM1', 'MYBL2', 'SPC24', 'SPC25', 'NCAPG', 'NCAPG2',
           'NCAPH', 'NCAPD3', 'SMC2', 'UBE2T', 'UBE2S', 'ORC6', 'GINS1', 'GINS4', 'CDC25A', 'PLK1', 'PLK4', 'SHCBP1', 'DEPDC1',
           'DEPDC1B', 'DIAPH3', 'CDCA4', 'CDCA5', 'ESCO2', 'SGO1', 'SGO2', 'KNSTRN', 'TROAP', 'FAM83D', 'BUB1B', 'OIP5', 'MND1',
           'PTTG1', 'RACGAP1', 'SKA1', 'SKA2', 'SKA3', 'POLE2', 'PKMYT1', 'TUBA1B', 'HMGN2', 'H2AFZ', 'H2AZ1', 'H2AFX', 'H2AX']
HISTONE_RE = r"^(HIST[1-4]H|H1-\d|H2AC\d|H2BC\d|H3C\d|H4C\d)"

a = sc.read_h5ad(EPI)
a.obs['TDS_sc'] = pd.read_csv(TDS_CSV, index_col=0)['TDS_sc'].reindex(a.obs_names).values
a = a[a.obs['source'].astype(str) != 'RM_internal'].copy()                  # single-cell libraries only
ex = pd.read_csv(EXCLUDE_CELLS)['barcode'].astype(str)
a = a[~a.obs_names.isin(ex)].copy()
print(f"[CELLS] {a.n_obs} | {a.obs['condition'].value_counts().to_dict()}", flush=True)
C = a.layers['counts']; C = C if sp.issparse(C) else sp.csr_matrix(C)
a.X = C.astype(np.float32).copy()
sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)

g = a.var_names.to_series()
excl_house = (g.str.match(r"^MT-") | g.str.match(r"^MT1[A-Z0-9]") | g.isin(["MT2A", "MT3"]) | g.str.match(r"^MTRNR")
              | (g.str.match(r"^RP[SL]\d") & ~g.str.match(r"^RPS6K")))
excl_cc = g.isin(CC_S + CC_G2M)
excl_plus = (g.isin(CC_PLUS) | g.str.match(HISTONE_RE)) & ~excl_cc
pool = a[:, ~(excl_house | excl_cc | excl_plus).values].copy()
sizes = pool.obs[HVG_BATCH].value_counts()
pool = pool[pool.obs[HVG_BATCH].isin(sizes[sizes >= MIN_CELLS].index)].copy()   # batches < 200 cells left out of HVG choice
chosen = None
for span in SPAN_LADDER:                                                 # loess span fallback for small batches
    try:
        sc.pp.highly_variable_genes(pool, n_top_genes=N_HVG, flavor="seurat_v3", layer="counts", batch_key=HVG_BATCH, span=span)
        chosen = span; break
    except Exception as e:
        print(f"[HVG] span {span} failed: {type(e).__name__}: {e}", flush=True)
if chosen is None:
    sys.exit("[HVG] all spans failed")
hvg = pool.var_names[pool.var['highly_variable']].tolist(); del pool
pd.Series(hvg, name='gene').to_csv(f"{OUT}/hvg_genes.csv", index=False)

b = a[:, hvg].copy()
b.var = pd.DataFrame(index=b.var_names)        # drop any stored 'highly_variable' flags so PCA uses all selected genes
sc.pp.scale(b, max_value=10)
sc.tl.pca(b, n_comps=N_PCS, svd_solver='arpack', random_state=0, mask_var=None)
assert b.varm['PCs'].shape[0] == len(hvg)
ho = harmonypy.run_harmony(np.asarray(b.obsm['X_pca']), b.obs, HARMONY_KEY, random_state=0)
Zc = np.asarray(ho.Z_corr); Zc = Zc if Zc.shape[0] == b.n_obs else Zc.T    # harmonypy versions differ in orientation
assert Zc.shape == b.obsm['X_pca'].shape
b.obsm['X_pca_harmony'] = Zc

out = ad.AnnData(obs=b.obs[['sample', 'condition', 'source', 'annotation', 'TDS_sc']].copy(),
                 obsm={'X_pca': np.asarray(b.obsm['X_pca'], dtype=np.float32),
                       'X_pca_harmony': np.asarray(b.obsm['X_pca_harmony'], dtype=np.float32)})
out.write_h5ad(f"{OUT}/cell_space.h5ad")
print(f"[SAVED] {OUT}/cell_space.h5ad ({out.n_obs} cells)", flush=True)
