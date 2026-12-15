"""
Per-cell thyroid differentiation score (TDS) and partial-EMT (p-EMT) score on the epithelial object.
TDS  = 16-gene TCGA thyroid differentiation panel; p-EMT = Puram et al. HNSCC partial-EMT signature.
Scores = scanpy score_genes on the log-normalised expression (X). Run from the repository root:
    python analysis/scores/tds_pemt_scores.py
Writes data/scores/TDS_per_cell.csv and data/scores/pEMT_per_cell.csv (read by the trajectory and the figure scripts).
"""
import os
import scanpy as sc

EPI = "data/epithelial_cells.h5ad"
OUT = "data/scores"
CELLTYPE, SAMPLE, COND = "annotation", "sample", "condition"
TDS_GENES = ['DIO1', 'DIO2', 'DUOX1', 'DUOX2', 'FOXE1', 'GLIS3', 'NKX2-1', 'PAX8',
             'SLC26A4', 'SLC5A5', 'SLC5A8', 'TG', 'THRA', 'THRB', 'TPO', 'TSHR']
PEMT_GENES = ['SERPINE1', 'TGFBI', 'MMP10', 'LAMC2', 'P4HA2', 'PDPN', 'ITGA5', 'LAMA3',
              'CDH13', 'TNC', 'MMP2', 'EMP3', 'INHBA', 'LAMB3', 'VIM']

os.makedirs(OUT, exist_ok=True)
data = sc.read_h5ad(EPI)
for name, genes in [('TDS', TDS_GENES), ('pEMT', PEMT_GENES)]:
    genes = [g for g in genes if g in data.var_names]
    sc.tl.score_genes(data, genes, score_name=f'{name}_sc', use_raw=False)
    data.obs[[CELLTYPE, SAMPLE, COND, f'{name}_sc']].to_csv(f"{OUT}/{name}_per_cell.csv")
    print(f"[{name}] {len(genes)} genes; mean per subset:\n"
          f"{data.obs.groupby(CELLTYPE, observed=True)[f'{name}_sc'].mean().round(3).to_string()}", flush=True)
