## Supplementary Figure 3 (S3A-S3D): PTC candidates. Run from the repository root:
##   Rscript plots/Supp_Fig_3/Supp_Fig_3.R           # all panels
##   Rscript plots/Supp_Fig_3/Supp_Fig_3.R S3B       # selected panels
## Writes figures/Supp_Fig_3/. DE input: analysis/DE/dediff_vs_HTA_* (PTC).
source("functions/paper_plots.R")   # dotplot_bb, lfc_scatter_dediff, per_patient/hta/immune_blood dotplots, run_panels
FIG <- "figures/Supp_Fig_3"; dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
HITS_PTC <- ptc_hits()                                   # surface-coding PTC candidates from the PTC DE table
cat("[PTC targets]", length(HITS_PTC), ":", paste(HITS_PTC, collapse = ", "), "\n")

## ---- S3A: all dedifferentiated subsets (PTC) vs HTA; x = % of PTC dedifferentiated cells expressing, y = log2FC
figS3A <- function() lfc_scatter_dediff("PTC", file.path(FIG, "SuppFig3A_PTC_LFC_scatter.pdf"), height = 8)
## ---- S3B: candidates across PTC patients (dedifferentiated cells, patients with >= 20 such cells; scaled 0-1 per gene)
figS3B <- function() per_patient_dotplot("PTC", HITS_PTC, file.path(FIG, "SuppFig3B_PTC_per_patient_dotplot.pdf"), width = 6.5, height = 7.5)
## ---- S3C: candidates across non-immune cells of all HTA tissues (+ housekeeping genes)
figS3C <- function() hta_dotplot(HITS_PTC, file.path(FIG, "SuppFig3C_PTC_HTA_dotplot.pdf"), width = 10, height = 8)
## ---- S3D: candidates across HTA immune subsets (left, + immune markers) and GTEx whole-blood bulk (right)
figS3D <- function() immune_blood_dotplot(HITS_PTC, file.path(FIG, "SuppFig3D_PTC"), width = 5, height = 9)

run_panels(list("S3A" = figS3A, "S3B" = figS3B, "S3C" = figS3C, "S3D" = figS3D))
