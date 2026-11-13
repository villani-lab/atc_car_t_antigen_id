# atc_car_t_antigen_id
CAR T therapy de novo antigen target identification project- ATC and PTC. Collaboration with the Jan Lab

## Layout

| Folder | Contents |
|---|---|
| `plots/<Figure>/` | one script per figure (`<Figure>.R` and/or `<Figure>.py`, by language), one function per panel |
| `plots/Supp_tables/` | supplementary tables (original-submission script) |
| [analysis](analysis) | upstream processing: HTA, epithelial object, DE, trajectory, inferCNV, Visium |
| [functions](functions) | shared helpers (`R_functions.R`, `paper_plots.R`, `python_functions.py`, `scRNAseq_processing.py`, `pubstyle.py`) |
| `data/` | placeholder for the processed objects (not distributed) |

Run everything from the repository root. Each figure script runs all of its panels, or only the panels named on the
command line:

```bash
Rscript plots/Figure_1/Figure_1.R            # 1C-1H
python  plots/Figure_1/Figure_1.py 1I 1K     # selected panels
```

Outputs go to `figures/<Figure>/`. The code for the original submission is tagged `original-submission`.

## Panels

| Panel | Script | Output (`figures/<Figure>/`) |
|---|---|---|
| 1A, 1B | schematics (no code) | |
| 1C | `Figure_1.R` | `Fig1C_cells_per_study.pdf`, `Fig1C_patients_per_study.pdf` |
| 1D | `Figure_1.R` | `Fig1D_lineage_UMAP.pdf` |
| 1E | `Figure_1.R` | `Fig1E_lineage_marker_dotplot.pdf` |
| 1F | `Figure_1.R` | `Fig1F_epithelial_UMAP.pdf` |
| 1G | `Figure_1.R` | `Fig1G_epithelial_marker_dotplot.pdf` |
| 1H | `Figure_1.R` | `Fig1H_condition_composition.pdf` |
| 1I | `Figure_1.py` | `Fig1I_FA_pseudotime.pdf` |
| 1J | `Figure_1.py` | `Fig1J_FA_TDS.pdf` |
| 1K | `Figure_1.py` | `Fig1K_FA_diagnosis.pdf` |
| 1L | `Figure_1.py` | `Fig1L_patient_TDS.pdf` (+ per-patient table and test results) |
| 2A | `Figure_2.R` | `Fig2A_ATC_LFC_scatter.pdf` |
| 2B | `Figure_2.py` | `Fig2B_targets_vs_healthy_dotplot.pdf` (+ dot and GTEx tables) |
| 2C | `Figure_2.py` | `Fig2C_proteome_healthy.pdf` |
| 2D | `Figure_2.py` | `Fig2D_visium_ATC_panel.pdf` (figure shows the H&E and IL13RA2 columns of two sections) |
| S1A | `Supp_Fig_1.R` | `SuppFig1A_cells_per_tissue.pdf` |
| S1B | `Supp_Fig_1.R` | `SuppFig1B_cells_per_tissue_by_atlas.pdf` |
| S1C–E | `Supp_Fig_1.R` | `SuppFig1C_lung_*.pdf`, `SuppFig1D_heart_*.pdf`, `SuppFig1E_muscle_*.pdf` (S1E chondrocyte and mesothelial-cell dotplots not generated) |
| S2A | `Supp_Fig_2.R` | `SuppFig2A_dataset_UMAP.pdf` |
| S2B | `Supp_Fig_2.R` | `SuppFig2B_lineage_by_dataset.pdf` |
| S2C | `Supp_Fig_2.R` | `SuppFig2C_donor_lineage_composition.pdf` |
| S2D | `Supp_Fig_2.R` | `SuppFig2D_epithelial_dataset_UMAP.pdf` |
| S2E | `Supp_Fig_2.R` | `SuppFig2E_donor_epithelial_composition.pdf` |
| S2F | `Supp_Fig_2.R` | `SuppFig2F_ATC_vs_PTC_volcano.pdf` |
| S2G | `Supp_Fig_2.R` | `SuppFig2G_TDS_dotplot.pdf` |
| S2H | `Supp_Fig_2.py` | `SuppFig2H_FA_epithelial_subsets.pdf` |
| S2I | `analysis/infercnv/infercnv_replot_hcl.R` (heatmap), `Supp_Fig_2.R` (subset colour bar) | `data/infercnv_v5/run_hcl/infercnv.png`, `SuppFig2I_inferCNV_subset_bar.pdf` |
| S3A | `Supp_Fig_3.R` | `SuppFig3A_PTC_LFC_scatter.pdf` |
| S3B | `Supp_Fig_3.R` | `SuppFig3B_PTC_per_patient_dotplot.pdf` |
| S3C | `Supp_Fig_3.R` | `SuppFig3C_PTC_HTA_dotplot.pdf` |
| S3D | `Supp_Fig_3.R` | `SuppFig3D_PTC_HTA_immune.pdf` (left), `SuppFig3D_PTC_GTEx_blood.pdf` (right) |
| S4A | `Supp_Fig_4.R` | `SuppFig4A_ATC_per_patient_dotplot.pdf` |
| S4B | `Supp_Fig_4.R` | `SuppFig4B_ATC_HTA_immune.pdf` (left), `SuppFig4B_ATC_GTEx_blood.pdf` (right) |
| S4C | `Supp_Fig_4.R` | `SuppFig4C_ATC_HTA_dotplot.pdf` |
| S4D | `Supp_Fig_4.R` | `SuppFig4D_ATC_mesench_LFC_scatter.pdf` (left), `SuppFig4D_ATC_ISG_LFC_scatter.pdf` (right) |
| S4E | `Supp_Fig_4.R` | `SuppFig4E_ATC_dediff_subsets_dotplot.pdf` |
| S4F | `Supp_Fig_4.py` | `SuppFig4F_FA_ATC_antigens.pdf` |
| S5A | `Supp_Fig_5.py` | `SuppFig5A_TDS_marker_dotplot.pdf` |
| S5B | `Supp_Fig_5.py` | `SuppFig5B_pEMT_dotplot.pdf` |
| S5C | `Supp_Fig_5.py` | `SuppFig5C_IL13RA2_vs_pEMT.pdf` |
| S5D | `Supp_Fig_5.py` | `SuppFig5D_visium_IL13RA2_vs_myCAF.pdf` |

Panels 1I–1L, S2H and S4F need the trajectory run first ([analysis/trajectory](analysis/trajectory)).
