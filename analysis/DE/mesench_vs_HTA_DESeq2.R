# Mesenchymal dedifferentiated cells (ATC and PTC) vs the Healthy Tissue Atlas, step 2: DESeq2 (Wald test,
# Benjamini-Hochberg). Tumour pseudobulks with < 50 cells are dropped; surface-coding genes are flagged from
# resources/surfaceome_genes.csv. Run from the repository root: Rscript analysis/DE/mesench_vs_HTA_DESeq2.R
suppressMessages({library(DESeq2); library(tidyverse); library(anndata)})

OUT <- "data/DE/mesench_vs_HTA"
TARGET <- "Mesenchymal_dediff"

all_data <- read_h5ad(file.path(OUT, "mesench_w_HTA_pb.h5ad"))
meta <- as.data.frame(all_data$obs)
count_mtx <- t(all_data$X)
storage.mode(count_mtx) <- "double"

# surfaceome = union of surface==TRUE genes from the existing result tables
is_true <- function(x) x %in% c(TRUE, "True", "TRUE", "true")
surf <- read.csv("resources/surfaceome_genes.csv")$gene

for (cond in c('ATC', 'PTC')) {
  mf <- meta %>%
    filter(!(object == 'epithelial' & condition != cond)) %>%
    filter(!(object == 'epithelial' & cluster != TARGET)) %>%
    filter(!(object == 'epithelial' & n_cells < 50))   # drop tumour pseudobulks < 50 cells (HTA kept)
  mf$condition <- relevel(factor(mf$condition), ref = "healthy")
  kept <- mf %>% filter(object == 'epithelial') %>% arrange(desc(n_cells))
  cat(sprintf("\n=== %s vs healthy: %d pseudobulks (%d %s-Mesench >=50 cells, %d HTA) ===\n",
              cond, nrow(mf), sum(mf$object=='epithelial'), cond, sum(mf$object=='HTA')))
  cat("  kept samples:", paste(sprintf("%s(%d)", kept$patient_id, kept$n_cells), collapse=", "), "\n")
  mtx <- as.matrix(count_mtx[, rownames(mf)]) + 1
  dds <- DESeqDataSetFromMatrix(countData = mtx, colData = mf, design = ~ condition)
  dds <- DESeq(dds)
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
