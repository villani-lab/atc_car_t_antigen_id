## Fig 2A-style LFC scatter for ISG_high (ATC vs Healthy Tissue Atlas). Reuses the existing
## ISG DE (same params as Mesench: >=50-cell filter, Cook's ON, surfaceome). Labels sig surface targets.
suppressMessages({library(tidyverse); library(ggrepel)})
REV <- "data/revisions"
FIG <- file.path(REV, "epithelial_scsn_scvi_v5", "figures", "paper")
df  <- read.csv(file.path(REV, "isg_high_vs_HTA_v5", "ATC_vs_HTA_ISG_final_results.csv"))

istrue <- function(x) x %in% c(TRUE, "True", "TRUE", "true")
sig  <- df$percent_non_zero_cells > 20 & df$log2FoldChange > 2 & !is.na(df$padj) & df$padj < 0.1
surf <- sig & istrue(df$surface_coding)
df$highlight <- "grey"; df$highlight[sig] <- "#f15a29"; df$highlight[surf] <- "#8dc63f"
df$label <- ifelse(surf, df$gene, NA)
cat("[ISG 2A] sig:", sum(sig), " surface:", sum(surf), "\n")
cat("ISG surface targets:", paste(df$gene[surf][order(-df$log2FoldChange[surf])], collapse=", "), "\n")

set.seed(1)
p <- ggplot(df, aes(percent_non_zero_cells, log2FoldChange)) +
  geom_point(aes(color = highlight)) + scale_color_identity() +
  geom_hline(yintercept = c(0, 2), linetype = "dashed") +
  geom_vline(xintercept = 20, linetype = "dashed") +
  geom_label_repel(aes(label = label), max.overlaps = Inf, force = 20, size = 2.8, seed = 1) +
  theme_classic() + xlab("% ISG_high cells expressing") + ylab("log2 Fold Change (ATC vs healthy)") +
  ggtitle("Fig 2A (ISG_high): ATC surface targets")
ggsave(file.path(FIG, "Fig2A_ISG_ATC_LFC_dotplot.pdf"), p, width = 4, height = 7, dpi = 600, bg = "transparent")
system(paste0("pdftoppm -png -r 140 -singlefile '", file.path(FIG, "Fig2A_ISG_ATC_LFC_dotplot"),
              ".pdf' '", file.path(FIG, "Fig2A_ISG_ATC_LFC_dotplot"), "'"))
cat("[DONE Fig2A ISG]\n")
