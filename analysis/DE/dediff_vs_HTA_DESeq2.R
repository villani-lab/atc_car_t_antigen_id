# Dedifferentiated epithelial cells vs the Healthy Tissue Atlas, step 2: DESeq2 (Wald test, Benjamini-Hochberg).
# Usage (from the repository root): Rscript analysis/DE/dediff_vs_HTA_DESeq2.R ATC   (or PTC)
# Tumour pseudobulks with < 50 cells are dropped. Surface-coding genes are flagged from resources/surfaceome_genes.csv.
# Candidates: log2FC > 2, padj < 0.1, expression coverage > 20% and surface-coding.
suppressMessages({library(DESeq2); library(tidyverse); library(anndata)})
COND <- commandArgs(trailingOnly = TRUE)[1]; if (is.na(COND)) COND <- "ATC"

OUT  <- "data/DE/dediff_vs_HTA"
TARGET <- "Dediff_combined"

all_data <- read_h5ad(file.path(OUT, "dediff_w_HTA_pb.h5ad"))
meta <- as.data.frame(all_data$obs)
count_mtx <- t(all_data$X); storage.mode(count_mtx) <- "double"

is_true <- function(x) x %in% c(TRUE, "True", "TRUE", "true")
surf <- read.csv("resources/surfaceome_genes.csv")$gene

mf <- meta %>%
  filter(!(object == 'epithelial' & condition != COND)) %>%
  filter(!(object == 'epithelial' & cluster != TARGET)) %>%
  filter(!(object == 'epithelial' & n_cells < 50))
mf$condition <- relevel(factor(mf$condition), ref = "healthy")
kept <- mf %>% filter(object == 'epithelial') %>% arrange(desc(n_cells))
cat(sprintf("\n=== %s dedifferentiated vs healthy: %d pseudobulks (%d %s >=50 cells, %d HTA) ===\n",
            COND, nrow(mf), sum(mf$object=='epithelial'), COND, sum(mf$object=='HTA')))
cat("  kept samples:", paste(sprintf("%s(%d)", kept$patient_id, kept$n_cells), collapse=", "), "\n")

mtx <- as.matrix(count_mtx[, rownames(mf)]) + 1
dds <- DESeqDataSetFromMatrix(countData = mtx, colData = mf, design = ~ condition)
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", COND, "healthy"))
df <- as.data.frame(res) %>% rownames_to_column("gene") %>% filter(!is.na(padj))
df$surface_coding <- is_true(df$gene %in% surf)
pct <- read.csv(file.path(OUT, sprintf("pct_%s_dediff.csv", COND)))
df <- left_join(df, pct, by = "gene")
write_csv(df, file.path(OUT, sprintf("%s_vs_HTA_final_results.csv", COND)))

over <- df %>% filter(log2FoldChange > 2, padj < 0.1, percent_non_zero_cells > 20) %>% arrange(desc(log2FoldChange))
cat(sprintf("\n=== %s dedifferentiated: %d overexpressed genes (LFC>2 & padj<0.1 & coverage>20) ===\n", COND, nrow(over)))
surf_cand <- over %>% filter(surface_coding)
cat(sprintf("=== of which %d are surface-coding candidates ===\n", nrow(surf_cand)))
print(surf_cand %>% mutate(across(c(log2FoldChange, padj, percent_non_zero_cells), ~signif(., 4))) %>%
        select(gene, baseMean, log2FoldChange, padj, percent_non_zero_cells))
write_csv(surf_cand, file.path(OUT, sprintf("%s_dediff_surface_candidates.csv", COND)))
cat("\n[DONE]\n")
