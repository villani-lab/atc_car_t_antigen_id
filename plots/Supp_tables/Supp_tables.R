## Supplementary Tables S2-S5 (R). Run from the repository root:
##   Rscript plots/Supp_tables/Supp_tables.R           # all tables
##   Rscript plots/Supp_tables/Supp_tables.R S4        # selected tables
## Writes tables/. Tables S6-S12: Supp_tables.py. Table S1 (dataset list) is curated; Table S13 is from co-authors.
suppressMessages({library(tidyverse); library(anndata); library(purrr)})
source("functions/paper_plots.R")   # run_panels
OUT <- "tables"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
ALL <- "data/analysis/ATC_PTC_healthy_final/all_cells_r2/pb/all_cells_r2_final.h5ad"   # all thyroid cells (original object)

## ---- S2: cell counts per HTA dataset x author-provided annotation x assigned tissue group
tableS2 <- function(){
  meta_data <- read_h5ad("data/healthy_atlas/healthy_atlas.h5ad")$obs
  t <- meta_data %>% select(source, annotation, broad_categories) %>%
    group_by(source, annotation, broad_categories) %>% summarise(counts = n(), .groups = "drop")
  write.csv(t, file.path(OUT, "TableS2_HTA_cell_counts.csv"), row.names = FALSE)
}

## ---- S3: cell counts per thyroid dataset x donor (with condition)
tableS3 <- function(){
  meta_data <- read_h5ad(ALL)$obs
  t <- meta_data %>% select(source, sample, condition) %>%
    group_by(source, sample, condition) %>% summarise(counts = n(), .groups = "drop")
  write.csv(t, file.path(OUT, "TableS3_thyroid_cell_counts_by_donor.csv"), row.names = FALSE)
}

## ---- S4: marker genes for the nine major lineages (AUROC + pseudobulk log2FC / P value), log2FC > 1 & P < 0.01
## Note: the "_adj_pval" columns hold the UNADJUSTED pseudobulk limma P value (pseudobulk_p_val), as in the published table.
tableS4 <- function(){
  de_res <- read.csv("data/analysis/ATC_PTC_healthy_final/all_cells_r2/pb/filtered_de_results.csv")
  df <- de_res %>% rename(gene = featurekey)
  celltype_map <- c("1" = "T_cells", "2" = "NK_cells", "3" = "B_cells", "4" = "Plasma_cells", "5" = "Myeloid_cells",
                    "6" = "Epithelial_cells", "7" = "Vascular_endothelial_cells", "8" = "Lymphatic_endothelial_cells",
                    "9" = "Fibroblasts")
  new_names <- names(df)
  for (i in names(celltype_map)) new_names <- gsub(paste0("X", i, "\\."), paste0(celltype_map[i], "."), new_names)
  df <- df %>% select(gene, all_of(names(df)[!grepl("^X10\\.", names(df))]))
  names(df) <- new_names
  filtered_tables <- map(celltype_map, function(celltype) {
    auroc_col <- paste0(celltype, ".auroc")
    logfc_col <- paste0(celltype, ".pseudobulk_log_fold_change")
    pval_col  <- paste0(celltype, ".pseudobulk_p_val")
    if (all(c(auroc_col, logfc_col, pval_col) %in% names(df))) {
      df %>% select(gene, all_of(auroc_col), all_of(logfc_col), all_of(pval_col)) %>%
        filter(!!sym(logfc_col) > 1, !!sym(pval_col) < 0.01) %>%
        rename(!!paste0(celltype, "_gene") := gene, !!paste0(celltype, "_auroc") := !!sym(auroc_col),
               !!paste0(celltype, "_log2FC") := !!sym(logfc_col), !!paste0(celltype, "_adj_pval") := !!sym(pval_col))
    } else NULL
  })
  filtered_tables <- compact(filtered_tables)
  max_rows <- max(map_int(filtered_tables, nrow))
  padded <- map(filtered_tables, function(tbl) {                       # pad to equal length, tables side by side
    if (nrow(tbl) < max_rows) {
      miss <- as.data.frame(matrix(NA, nrow = max_rows - nrow(tbl), ncol = ncol(tbl))); colnames(miss) <- colnames(tbl)
      tbl <- bind_rows(tbl, miss)
    }
    tbl
  })
  write_csv(bind_cols(padded), file.path(OUT, "TableS4_lineage_markers.csv"))
}

## ---- S5: cell counts and percentages per donor x major lineage
tableS5 <- function(){
  meta_data <- read_h5ad(ALL)$obs
  t <- meta_data %>% select(sample, cell_type) %>%
    group_by(sample) %>% mutate(total_cells = n(), .groups = "drop") %>% ungroup() %>%
    group_by(sample, cell_type) %>% mutate(cell_type_counts = n(), .groups = "drop") %>% ungroup() %>%
    mutate(percentage = (cell_type_counts / total_cells) * 100) %>% unique()
  write.csv(t, file.path(OUT, "TableS5_lineage_counts_by_donor.csv"), row.names = FALSE)
}

run_panels(list("S2" = tableS2, "S3" = tableS3, "S4" = tableS4, "S5" = tableS5))
