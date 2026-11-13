# DESeq2: COMBINED dedifferentiated + squamous vs Healthy Tissue Atlas, condition from argv (ATC|PTC).
# Reuses the existing dediff4_w_HTA_pb.h5ad (pseudobulked by sample x dediff4 x condition, all conditions).
# Reports candidates at log2FC>2 & padj<0.1 & expression_coverage>20 (+surface).
suppressMessages({library(DESeq2); library(tidyverse); library(anndata)})
COND <- commandArgs(trailingOnly = TRUE)[1]; if (is.na(COND)) COND <- "ATC"

OUT  <- "data/revisions/dediff4_vs_HTA_v5"
ORIG <- "data/ATC_PTC_healthy_final/epithelial_cells_r2"
TARGET <- "Dediff_combined"

all_data <- read_h5ad(file.path(OUT, "dediff4_w_HTA_pb.h5ad"))
meta <- as.data.frame(all_data$obs)
count_mtx <- t(all_data$X); storage.mode(count_mtx) <- "double"

is_true <- function(x) x %in% c(TRUE, "True", "TRUE", "true")
atc_s <- read.csv(file.path(ORIG, "ATC_final_results.csv"))
ptc_s <- read.csv(file.path(ORIG, "PTC_final_results.csv"))
surf <- unique(c(atc_s$gene[is_true(atc_s$surface_coding)], ptc_s$gene[is_true(ptc_s$surface_coding)]))
cat(sprintf("[SURFACE] reconstructed surfaceome: %d genes\n", length(surf)))

mf <- meta %>%
  filter(!(object == 'epithelial' & condition != COND)) %>%
  filter(!(object == 'epithelial' & cluster != TARGET)) %>%
  filter(!(object == 'epithelial' & n_cells < 50))
mf$condition <- relevel(factor(mf$condition), ref = "healthy")
kept <- mf %>% filter(object == 'epithelial') %>% arrange(desc(n_cells))
cat(sprintf("\n=== %s combined dediff+squamous vs healthy: %d pseudobulks (%d %s >=50 cells, %d HTA) ===\n",
            COND, nrow(mf), sum(mf$object=='epithelial'), COND, sum(mf$object=='HTA')))
cat("  kept samples:", paste(sprintf("%s(%d)", kept$patient_id, kept$n_cells), collapse=", "), "\n")

mtx <- as.matrix(count_mtx[, rownames(mf)]) + 1
dds <- DESeqDataSetFromMatrix(countData = mtx, colData = mf, design = ~ condition)
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", COND, "healthy"))
df <- as.data.frame(res) %>% rownames_to_column("gene") %>% filter(!is.na(padj))
df$surface_coding <- is_true(df$gene %in% surf)
pct <- read.csv(file.path(OUT, sprintf("pct_%s_dediff4.csv", COND)))
df <- left_join(df, pct, by = "gene")
write_csv(df, file.path(OUT, sprintf("%s_vs_HTA_final_results.csv", COND)))

over <- df %>% filter(log2FoldChange > 2, padj < 0.1, percent_non_zero_cells > 20) %>% arrange(desc(log2FoldChange))
cat(sprintf("\n=== %s combined dediff+squamous: %d OVEREXPRESSED genes (LFC>2 & padj<0.1 & exp_cov>20) ===\n", COND, nrow(over)))
surf_cand <- over %>% filter(surface_coding)
cat(sprintf("=== of which %d are SURFACE-CODING candidates ===\n", nrow(surf_cand)))
print(surf_cand %>% mutate(across(c(log2FoldChange, padj, percent_non_zero_cells), ~signif(., 4))) %>%
        select(gene, baseMean, log2FoldChange, padj, percent_non_zero_cells))
write_csv(surf_cand, file.path(OUT, sprintf("%s_dediff4_surface_candidates.csv", COND)))
cat("\n[DONE]\n")
