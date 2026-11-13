# Analysis

Upstream steps that build the objects the figure scripts read. Run every script from the
repository root; all inputs and outputs are under `data/`. Scripts are listed in run order.

| Folder | Scripts | What it makes |
|---|---|---|
| `HTA/` | `build_HTA_rebuild.py`, `build_HTA_rebuild_blood.py` | Healthy Tissue Atlas (non-immune, immune, pseudobulk) and GTEx whole-blood bulk object |
| `epithelial/` | `epithelial_hvg_v4.py` → `epithelial_scvi_v4.py` → `epithelial_v4_subcluster.py` → `epithelial_v4_finalize.py` | epithelial v4 object (HVG, scVI, cluster surgery) |
| | `find_immune_in_mesench.py` → `find_immune_iter2.py` | immune-contaminating cells removed from the mesenchymal cluster |
| | `epi_v5_manifest.py` → `reembed_hvg.py <barcodes.csv> <out_dir>` → `reembed_scvi.py <barcodes.csv> <out_dir> <leiden_res>` → `epi_v5_annotate.py` → `epi_v5_finalize.py` → `epi_v5_tds_pemt.py` | final epithelial object (epi_v5): five annotated subsets, TDS and p-EMT scores |
| | `atc_mesench_2clust.py` → `atc_mesench_more_clust.py` → `atc_mesench_merge13.py` | ATC mesenchymal-dedifferentiated sub-states (Supp. Fig. 5) |
| `DE/` | `dediff4_HTA_prep_ATC.py` → `dediff4_HTA_DEGs_ATC.R`; `dediff4_HTA_DEGs.R PTC`; `dediff4_pct_PTC.py` | all dedifferentiated subsets vs HTA, ATC and PTC (Fig. 2A, Supp. Fig. 3, 4A–C, 4E) |
| | `mesench_HTA_prep_v5.py` → `mesench_HTA_DEGs_v5.R`; `pct_isg.py` → `mesench_HTA_DEGs_ISG.R` | mesenchymal-dedifferentiated and ISG-high vs HTA (Supp. Fig. 4D) |
| | `mesench_ptc_atc_pseudobulk_v5.py` → `mesench_ptc_atc_deseq2_v5.R` | ATC vs PTC DESeq2 within mesenchymal dedifferentiated cells (Supp. Fig. 2F) |
| `trajectory/` | see [trajectory/README.md](trajectory/README.md) | Palantir pseudotime, patient-level test, ForceAtlas2 layout (Fig. 1I–L) |
| `infercnv/` | `infercnv_build_inputs.R` → `infercnv_run.R` → `infercnv_replot_hcl.R` | inferCNV on ATC cells vs healthy reference; heatmap with hierarchical clustering + dendrogram (Supp. Fig. 2I) |
| `visium/` | `gse250521_atc_visium_process.py` | processed GSE250521 ATC Visium sections (Fig. 2D, Supp. Fig. 5D) |
| `original_submission/` | `build_HTA.py`, `prepare_for_DEGs.py`, `DEGs.R` | original-submission versions, kept for reference |
