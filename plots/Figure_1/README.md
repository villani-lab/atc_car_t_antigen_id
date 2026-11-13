# Figure 1

Run every script from the repository root. Panels 1I–1L need the trajectory run in
[analysis/trajectory](../../analysis/trajectory) first.

| Panel | Script | Output |
|---|---|---|
| 1A, 1B | schematics (no code) | |
| 1C | `Figure_1.R` | `data/Fig_1D_thyroid_data_dataset_comps.pdf`, `data/Fig_1D_thyroid_data_dataset_patient_comps.pdf` |
| 1D | `Figure_1.R` | `data/Fig_1E_thyroid_data_cell_type_UMAP.pdf` |
| 1E | `Figure_1.R` | `data/Fig_1E_thyroid_data_cell_type_marker_genes.pdf` |
| 1F | `paper_recolor.R` | `data/revisions/epithelial_scsn_scvi_v5/figures/paper/Fig1A_epi_v5_UMAP_cluster.pdf` |
| 1G | `paper_fig1c_2b.R` | `data/revisions/epithelial_scsn_scvi_v5/figures/paper/Fig1C_marker_dotplot.pdf` |
| 1H | `paper_recolor.R` | `data/revisions/epithelial_scsn_scvi_v5/figures/paper/Fig1B_condition_cluster_composition.pdf` |
| 1I | `epi_v5_paper_fa_cells_pseudotime.py` | `data/revisions/palantir_metacell/6_cells_noCCplus_clean/forceatlas_projected_all_ptc/figures/paper_FA_cells_pseudotime.pdf` |
| 1J | `epi_v5_cells_fa_project_figures.py` | `data/revisions/palantir_metacell/6_cells_noCCplus_clean/forceatlas_projected_all_ptc/figures/paper_FA_cells_TDS.pdf` |
| 1K | `epi_v5_paper_fa_cells_diagnosis.py` | `data/revisions/palantir_metacell/6_cells_noCCplus_clean/forceatlas_projected_all_ptc/figures/paper_FA_cells_diagnosis.pdf` |
| 1L | `epi_v5_paper_patient_tds.py` | `data/revisions/palantir_metacell/6_cells_noCCplus_clean/patient_TDS/paper_patient_TDS.pdf` |

Notes
- `Figure_1.R` is the original-submission script (it also writes Supp. Fig. 1A, see
  [Supp_Fig_1](../Supp_Fig_1)). Its output names follow the original numbering. Its
  epithelial sections (`Fig_1F`–`Fig_1H` outputs) are superseded by the revised scripts above.
- `epi_v5_cells_fa_project_figures.py` also writes `all_cells_fa_coordinates.csv` (ForceAtlas2
  layout + pseudotime for all cells), which 1I, 1K, 1L, Supp. Fig. 2H and Supp. Fig. 4F read.
  Run it first: `RUN_DIR=data/revisions/palantir_metacell/6_cells_noCCplus_clean python plots/Figure_1/epi_v5_cells_fa_project_figures.py`.
- `paper_recolor.R` also writes Supp. Fig. 2E.
