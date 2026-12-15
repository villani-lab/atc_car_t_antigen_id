# Analysis

Steps that produce the inputs of the figure and table scripts. Run from the repository root, in this order.

| Step | Script(s) | Output |
|---|---|---|
| Healthy Tissue Atlas | `HTA/build_HTA.py` | `data/HTA/` |
| TDS / p-EMT scores | `scores/tds_pemt_scores.py` | `data/scores/` |
| Epithelial subset markers | `markers/epithelial_subset_markers.py` | `data/markers/` |
| Dedifferentiated cells vs HTA | `DE/dediff_vs_HTA_prep.py` → `DE/dediff_vs_HTA_DESeq2.R ATC` and `PTC` | `data/DE/dediff_vs_HTA/` |
| Mesenchymal / ISG-high cells vs HTA | `DE/mesench_vs_HTA_prep.py` → `DE/mesench_vs_HTA_DESeq2.R`, `DE/isg_vs_HTA_DESeq2.R` | `data/DE/mesench_vs_HTA/`, `data/DE/isg_vs_HTA/` |
| ATC vs PTC (mesenchymal dedifferentiated) | `DE/mesench_ATC_vs_PTC_pseudobulk.py` → `DE/mesench_ATC_vs_PTC_DESeq2.R` | `data/DE/mesench_ATC_vs_PTC/` |
| Trajectory | `trajectory/1_state_space.py` → `2_palantir_patient_test.py` → `3_forceatlas_layout.py` | `data/trajectory/` |
| inferCNV | `infercnv/infercnv_build_inputs.R` → `infercnv_run.R` → `infercnv_replot_hcl.R` | `data/infercnv/` |
| Visium | `visium/gse250521_atc_visium_process.py` | `data/visium/processed/` |

`trajectory/excluded_cells.csv` lists the 62 cells removed before the trajectory (non-thyroid mucosal program, low
counts); `trajectory/hvg_excluded_genes.csv` lists the genes kept out of highly-variable-gene selection.
