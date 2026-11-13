# DESeq2: ISG_high (ATC / PTC) vs Healthy Tissue Atlas. Same pipeline as Mesench:
#  - shared pseudobulk (mesench_w_HTA_pb.h5ad), TARGET = ISG_high
#  - >=50-cell tumor-sample filter, Cook's ON (default), surfaceome filtering
suppressMessages({library(DESeq2); library(tidyverse); library(anndata)})

PBDIR <- "data/revisions/mesench_vs_HTA_v5"
OUT   <- "data/revisions/isg_high_vs_HTA_v5"
ORIG  <- "data/ATC_PTC_healthy_final/epithelial_cells_r2"
TARGET <- "ISG_high"
dir.create(OUT, showWarnings = FALSE)

all_data <- read_h5ad(file.path(PBDIR, "mesench_w_HTA_pb.h5ad"))
meta <- as.data.frame(all_data$obs)
count_mtx <- t(all_data$X); storage.mode(count_mtx) <- "double"

is_true <- function(x) x %in% c(TRUE, "True", "TRUE", "true")
atc_s <- read.csv(file.path(ORIG, "ATC_final_results.csv"))
ptc_s <- read.csv(file.path(ORIG, "PTC_final_results.csv"))
surf <- unique(c(atc_s$gene[is_true(atc_s$surface_coding)], ptc_s$gene[is_true(ptc_s$surface_coding)]))
cat(sprintf("[SURFACE] reconstructed surfaceome: %d genes\n", length(surf)))

for (cond in c('ATC', 'PTC')) {
  mf <- meta %>%
    filter(!(object == 'epithelial' & condition != cond)) %>%
    filter(!(object == 'epithelial' & cluster != TARGET)) %>%
    filter(!(object == 'epithelial' & n_cells < 50))
  mf$condition <- relevel(factor(mf$condition), ref = "healthy")
  kept <- mf %>% filter(object == 'epithelial') %>% arrange(desc(n_cells))
  cat(sprintf("\n=== %s ISG_high vs healthy: %d pseudobulks (%d %s ISG_high >=50 cells, %d HTA) ===\n",
              cond, nrow(mf), sum(mf$object=='epithelial'), cond, sum(mf$object=='HTA')))
  cat("  kept samples:", paste(sprintf("%s(%d)", kept$patient_id, kept$n_cells), collapse=", "), "\n")
  if (sum(mf$object == 'epithelial') < 2) { cat("  <2 tumor samples >=50 cells — skipping DESeq2 for", cond, "\n"); next }

  mtx <- as.matrix(count_mtx[, rownames(mf)]) + 1
  dds <- DESeqDataSetFromMatrix(countData = mtx, colData = mf, design = ~ condition)
  dds <- DESeq(dds)
  res <- results(dds, contrast = c("condition", cond, "healthy"))
  df <- as.data.frame(res) %>% rownames_to_column("gene") %>% filter(!is.na(padj))
  df$surface_coding <- is_true(df$gene %in% surf)
  pct <- read.csv(file.path(OUT, sprintf("pct_%s_ISG_high.csv", cond)))
  df <- left_join(df, pct, by = "gene")
  write_csv(df, file.path(OUT, sprintf("%s_vs_HTA_ISG_final_results.csv", cond)))

  up <- df %>% filter(padj < 0.05, log2FoldChange > 0) %>% arrange(desc(log2FoldChange))
  cat(sprintf("--- %s ISG_high: TOP 20 upregulated vs healthy ---\n", cond))
  print(up %>% head(20) %>% mutate(across(c(log2FoldChange, padj, percent_non_zero_cells), ~signif(., 3))) %>%
          select(gene, log2FoldChange, padj, surface_coding, percent_non_zero_cells))
  cat(sprintf("\n--- %s ISG_high: TOP 20 SURFACE-CODING candidates ---\n", cond))
  print(up %>% filter(surface_coding) %>% arrange(desc(log2FoldChange)) %>% head(20) %>%
          mutate(across(c(log2FoldChange, padj, percent_non_zero_cells), ~signif(., 3))) %>%
          select(gene, log2FoldChange, padj, percent_non_zero_cells))
}
cat("\n[DONE]\n")
