# DESeq2: Mesenchymal_dediff (ATC / PTC) vs Healthy Tissue Atlas.
# Adapted from atc_car_t_antigen_id/analysis/DEGs.R.
#  - cluster filter -> "Mesenchymal_dediff" (v4 annotation)
#  - surfaceome labels reconstructed from existing ATC/PTC_final_results.csv (no xlsx)
#  - merges % Mesenchymal_dediff cells expressing (from prep) and prints top 20 + surface candidates
suppressMessages({library(DESeq2); library(tidyverse); library(anndata)})

OUT <- "data/revisions/mesench_vs_HTA_v5"
ORIG <- "data/ATC_PTC_healthy_final/epithelial_cells_r2"
TARGET <- "Mesenchymal_dediff"

all_data <- read_h5ad(file.path(OUT, "mesench_w_HTA_pb.h5ad"))
meta <- as.data.frame(all_data$obs)
count_mtx <- t(all_data$X)
storage.mode(count_mtx) <- "double"

# surfaceome = union of surface==TRUE genes from the existing result tables
is_true <- function(x) x %in% c(TRUE, "True", "TRUE", "true")
atc_s <- read.csv(file.path(ORIG, "ATC_final_results.csv"))
ptc_s <- read.csv(file.path(ORIG, "PTC_final_results.csv"))
surf <- unique(c(atc_s$gene[is_true(atc_s$surface_coding)], ptc_s$gene[is_true(ptc_s$surface_coding)]))
cat(sprintf("[SURFACE] reconstructed surfaceome: %d genes (from ATC/PTC result tables)\n", length(surf)))

for (cond in c('ATC', 'PTC')) {
  mf <- meta %>%
    filter(!(object == 'epithelial' & condition != cond)) %>%
    filter(!(object == 'epithelial' & cluster != TARGET)) %>%
    filter(!(object == 'epithelial' & n_cells < 50))   # drop tumor Mesench samples <50 cells (HTA kept)
  mf$condition <- relevel(factor(mf$condition), ref = "healthy")
  kept <- mf %>% filter(object == 'epithelial') %>% arrange(desc(n_cells))
  cat(sprintf("\n=== %s vs healthy: %d pseudobulks (%d %s-Mesench >=50 cells, %d HTA) ===\n",
              cond, nrow(mf), sum(mf$object=='epithelial'), cond, sum(mf$object=='HTA')))
  cat("  kept samples:", paste(sprintf("%s(%d)", kept$patient_id, kept$n_cells), collapse=", "), "\n")
  mtx <- as.matrix(count_mtx[, rownames(mf)]) + 1
  dds <- DESeqDataSetFromMatrix(countData = mtx, colData = mf, design = ~ condition)
  dds <- DESeq(dds)
  # Cook's ON (default): the >=50-cell sample filter removes the tiny noise pseudobulks that
  # made IL13RA2 (ATC09-driven) look like a technical outlier; it now passes standard DESeq2.
  res <- results(dds, contrast = c("condition", cond, "healthy"))
  df <- as.data.frame(res) %>% rownames_to_column("gene") %>% filter(!is.na(padj))
  df$surface_coding <- is_true(df$gene %in% surf)
  pct <- read.csv(file.path(OUT, sprintf("pct_%s_Mesench.csv", cond)))
  df <- left_join(df, pct, by = "gene")
  write_csv(df, file.path(OUT, sprintf("%s_vs_HTA_final_results.csv", cond)))

  up <- df %>% filter(padj < 0.05, log2FoldChange > 0) %>% arrange(desc(log2FoldChange))
  cat(sprintf("--- %s: TOP 20 upregulated vs healthy (by log2FC, padj<0.05) ---\n", cond))
  print(up %>% head(20) %>% mutate(across(c(log2FoldChange, padj, percent_non_zero_cells), ~signif(., 3))) %>%
          select(gene, log2FoldChange, padj, surface_coding, percent_non_zero_cells))
  surf_cand <- up %>% filter(surface_coding) %>% arrange(desc(log2FoldChange))
  cat(sprintf("\n--- %s: TOP 20 SURFACE-CODING candidates (surface & up & padj<0.05) ---\n", cond))
  print(surf_cand %>% head(20) %>% mutate(across(c(log2FoldChange, padj, percent_non_zero_cells), ~signif(., 3))) %>%
          select(gene, log2FoldChange, padj, percent_non_zero_cells))
}
cat("\n[DONE]\n")
