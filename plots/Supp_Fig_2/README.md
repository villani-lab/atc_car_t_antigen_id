# Supplementary Figure 2

Run every script from the repository root.

| Panel | Script | Output |
|---|---|---|
| S2A | `Supp_Fig_2.R` | `data/Supp_Fig_2A_thyroid_data_dataset_UMAP.pdf` |
| S2B | `Supp_Fig_2.R` | `data/Supp_Fig_2B_thyroid_data_cell_type_dataset_comps.pdf` |
| S2C | `Supp_Fig_2.R` | `data/Supp_Fig_2C_thyroid_data_sample_cell_type_comps.pdf` |
| S2D | `paper_Figure1_Supp2.R` | `data/revisions/epithelial_scsn_scvi_v5/figures/paper/SuppFig2A_epi_v5_UMAP_source.pdf` |
| S2E | `../Figure_1/paper_recolor.R` | `data/revisions/epithelial_scsn_scvi_v5/figures/paper/SuppFig2B_per_sample_cluster_composition.pdf` |
| S2F | `mesench_ptc_atc_deseq2_v5.R` | `data/revisions/epithelial_scsn_scvi_v5/figures/paper/Fig1G_volcano_ATC_vs_PTC_mesench_dediff.pdf` |
| S2G | `paper_supp2c.R` | `data/revisions/epithelial_scsn_scvi_v5/figures/paper/SuppFig2C_TDS_aggregate_dotplot.pdf` |
| S2H | `epi_v5_paper_fa_cells_states_colored.py` | `data/revisions/palantir_metacell/6_cells_noCCplus_clean/forceatlas_projected_all_ptc/figures/paper_FA_cells_states_colored.pdf` |
| S2I | `infercnv_replot_hcl.R` (heatmap), `paper_fig1h_infercnv.R` (cluster colour bar) | `data/infercnv_v5/run_hcl/`, `data/revisions/epithelial_scsn_scvi_v5/figures/paper/Fig1H_inferCNV_cell_type_bar.pdf` |

Notes
- `Supp_Fig_2.R` is the original-submission script; its epithelial sections (`Supp_Fig_2D`–`2F`
  outputs) are superseded by the revised scripts above.
- S2F: input pseudobulk from `analysis/DE/mesench_ptc_atc_pseudobulk_v5.py`.
- S2H needs `all_cells_fa_coordinates.csv` from `plots/Figure_1/epi_v5_cells_fa_project_figures.py`.
- S2I: inferCNV inputs and run are in [analysis/infercnv](../../analysis/infercnv).
