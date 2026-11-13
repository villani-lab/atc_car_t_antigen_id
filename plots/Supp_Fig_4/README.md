# Supplementary Figure 4

Run every script from the repository root.

| Panel | Script | Output |
|---|---|---|
| S4A | `Rscript plots/Figure_2/paper_dotplots_dediff4.R epi` | `data/revisions/epithelial_scsn_scvi_v5/figures/paper_dediff4/Fig2B_ATC_per_patient_dotplot.pdf` |
| S4B | `Rscript plots/Figure_2/paper_dotplots_dediff4.R immune` | `data/revisions/epithelial_scsn_scvi_v5/figures/paper_dediff4/Fig2D_healthy_immune_dotplot.pdf` (left), `data/revisions/epithelial_scsn_scvi_v5/figures/paper_dediff4/Fig2D_ATC_GTEx_whole_blood_companion.pdf` (right) |
| S4C | `Rscript plots/Figure_2/paper_dotplots_dediff4.R atlas` | `data/revisions/epithelial_scsn_scvi_v5/figures/paper_dediff4/Fig2C_healthy_atlas_dotplot.pdf` |
| S4D | `paper_revise.R` (left), `paper_fig2a_isg.R` (right) | `data/revisions/epithelial_scsn_scvi_v5/figures/paper/Fig2A_ATC_LFC_dotplot.pdf`, `data/revisions/epithelial_scsn_scvi_v5/figures/paper/Fig2A_ISG_ATC_LFC_dotplot.pdf` |
| S4E | `Rscript plots/Figure_2/paper_dotplots_dediff4.R clusters` | `data/revisions/epithelial_scsn_scvi_v5/figures/paper_dediff4/Fig2_epi_clusters_5targets_dotplot.pdf` |
| S4F | `epi_v5_paper_fa_cells_genes.py` | `data/revisions/palantir_metacell/6_cells_noCCplus_clean/forceatlas_projected_all_ptc/figures/paper_FA_cells_ATC_antigens.pdf` |

S4F command:

```bash
RUN_DIR=data/revisions/palantir_metacell/6_cells_noCCplus_clean \
FIG_NAME=paper_FA_cells_ATC_antigens \
ROWS_SPEC="ATC antigens:TMEM158,IL13RA2,CD163L1,FZD1,CD70" \
python plots/Supp_Fig_4/epi_v5_paper_fa_cells_genes.py
```

Notes
- S4D inputs: `analysis/DE/mesench_HTA_DEGs_v5.R` (left) and `analysis/DE/mesench_HTA_DEGs_ISG.R` (right).
- `paper_revise.R` also writes other original-numbering panels into the same folder; only
  `Fig2A_ATC_LFC_dotplot.pdf` is used here.
