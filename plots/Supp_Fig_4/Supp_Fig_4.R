## Supplementary Figure 4, R panels (S4A-S4E): ATC candidates. Run from the repository root:
##   Rscript plots/Supp_Fig_4/Supp_Fig_4.R           # all panels
##   Rscript plots/Supp_Fig_4/Supp_Fig_4.R S4D       # selected panels
## Writes figures/Supp_Fig_4/. Python panel (S4F): Supp_Fig_4.py.
source("functions/paper_plots.R")   # dotplot_bb, per_patient/hta/immune_blood dotplots, HITS_ATC, run_panels
FIG <- "figures/Supp_Fig_4"; dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
REV <- "data/revisions"
EPI <- file.path(REV, "epithelial_scsn_scvi_v5", "epithelial_scsn_annotated2.h5ad")

## ---- S4A: candidates across ATC patients (dedifferentiated cells, patients with >= 20 such cells; scaled 0-1 per gene)
figS4A <- function() per_patient_dotplot("ATC", HITS_ATC, file.path(FIG, "SuppFig4A_ATC_per_patient_dotplot.pdf"), width = 4, height = 3.5)
## ---- S4B: candidates across HTA immune subsets (left, + immune markers) and GTEx whole-blood bulk (right)
figS4B <- function() immune_blood_dotplot(HITS_ATC, file.path(FIG, "SuppFig4B_ATC"), width = 4.5, height = 6)
## ---- S4C: candidates across non-immune cells of all HTA tissues (+ housekeeping genes)
figS4C <- function() hta_dotplot(HITS_ATC, file.path(FIG, "SuppFig4C_ATC_HTA_dotplot.pdf"), width = 9.5, height = 4.5)

## ---- S4D: ATC mesenchymal dedifferentiated (left) and ISG-high (right) cells vs HTA; x = % of cells expressing, y = log2FC.
## Red = tumour-associated (log2FC > 2, padj < 0.1, > 20% of cells); green = also surface-coding. DE: analysis/DE (mesench_HTA_*).
figS4D <- function(){
  istrue <- function(x) x %in% c(TRUE, "True", "TRUE", "true")
  # left: mesenchymal dedifferentiated
  df <- read.csv(file.path(REV, "mesench_vs_HTA_v5", "ATC_vs_HTA_final_results.csv"))
  sig <- df$percent_non_zero_cells > 20 & df$log2FoldChange > 2 & !is.na(df$padj) & df$padj < 0.1
  df$highlight <- "grey"; df$highlight[sig] <- "#f15a29"; df$highlight[sig & istrue(df$surface_coding)] <- "#8dc63f"
  df$label <- ifelse(sig & istrue(df$surface_coding), df$gene, NA); df$label <- ifelse(df$gene == "ICAM1", "ICAM1", df$label)
  p <- ggplot(df, aes(percent_non_zero_cells, log2FoldChange)) + geom_point(aes(color = highlight)) + scale_color_identity() +
    geom_hline(yintercept = c(0, 2), linetype = "dashed") + geom_vline(xintercept = 20, linetype = "dashed") +
    geom_label_repel(aes(label = label), max.overlaps = Inf, force = 20) + theme_classic() +
    xlab("% Malignant / EMT cells expressing") + ylab("log2 Fold Change (ATC vs healthy)") + noital
  f <- file.path(FIG, "SuppFig4D_ATC_mesench_LFC_scatter.pdf")
  ggsave(f, p, width = 4, height = 7, dpi = 600, bg = "transparent"); to_png(f, 130)
  # right: ISG-high
  df <- read.csv(file.path(REV, "isg_high_vs_HTA_v5", "ATC_vs_HTA_ISG_final_results.csv"))
  sig  <- df$percent_non_zero_cells > 20 & df$log2FoldChange > 2 & !is.na(df$padj) & df$padj < 0.1
  surf <- sig & istrue(df$surface_coding)
  df$highlight <- "grey"; df$highlight[sig] <- "#f15a29"; df$highlight[surf] <- "#8dc63f"
  df$label <- ifelse(surf, df$gene, NA)
  cat("ISG-high surface targets:", paste(df$gene[surf][order(-df$log2FoldChange[surf])], collapse = ", "), "\n")
  set.seed(1)
  p <- ggplot(df, aes(percent_non_zero_cells, log2FoldChange)) + geom_point(aes(color = highlight)) + scale_color_identity() +
    geom_hline(yintercept = c(0, 2), linetype = "dashed") + geom_vline(xintercept = 20, linetype = "dashed") +
    geom_label_repel(aes(label = label), max.overlaps = Inf, force = 20, size = 2.8, seed = 1) +
    theme_classic() + xlab("% ISG_high cells expressing") + ylab("log2 Fold Change (ATC vs healthy)") +
    ggtitle("ISG_high: ATC surface targets")
  f <- file.path(FIG, "SuppFig4D_ATC_ISG_LFC_scatter.pdf")
  ggsave(f, p, width = 4, height = 7, dpi = 600, bg = "transparent"); to_png(f)
}

## ---- S4E: five ATC candidates across the dedifferentiated subsets of ATC patients
figS4E <- function(){
  clust_lv <- c("Mesenchymal_dediff", "ISG_high", "Squamous_transdiff", "Mesenchymal_dediff_cycling")
  g5 <- c("IL13RA2", "TMEM158", "FZD1", "CD163L1", "CD70")
  data <- load_once(EPI)
  data <- data[data$obs$condition == "ATC" & as.character(data$obs$epi_v5_annot) %in% clust_lv, ]
  cat("ATC cells in the 4 dedifferentiated subsets:", data$n_obs, "\n")
  dotplot_bb(data, g5, "epi_v5_annot", rev(clust_lv), file.path(FIG, "SuppFig4E_ATC_dediff_subsets_dotplot.pdf"),
             width = 3.5, height = 2.8, transpose = TRUE, gene_levels = g5)
}

## panels sharing an object run back to back (one object in memory at a time)
run_panels(list("S4A" = figS4A, "S4E" = figS4E, "S4C" = figS4C, "S4B" = figS4B, "S4D" = figS4D))
