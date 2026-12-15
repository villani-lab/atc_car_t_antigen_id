## Figure 2, R panel (2A). Run from the repository root:  Rscript plots/Figure_2/Figure_2.R
## Writes figures/Figure_2/. Python panels (2B-2D): Figure_2.py.
source("functions/paper_plots.R")   # lfc_scatter_dediff, run_panels
FIG <- "figures/Figure_2"; dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

## ---- 2A: all dedifferentiated subsets (ATC) vs HTA; x = % of ATC dedifferentiated cells expressing, y = log2FC.
## Red = tumour-associated (log2FC > 2, padj < 0.1, > 20% of cells); turquoise = also surface-coding. DE: analysis/DE/dediff_vs_HTA_*.
fig2A <- function() lfc_scatter_dediff("ATC", file.path(FIG, "Fig2A_ATC_LFC_scatter.pdf"), height = 7)

run_panels(list("2A" = fig2A))
