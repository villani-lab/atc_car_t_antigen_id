## Figure 1, R panels (1C-1H). Run from the repository root:
##   Rscript plots/Figure_1/Figure_1.R           # all panels
##   Rscript plots/Figure_1/Figure_1.R 1C 1G     # selected panels
## Writes figures/Figure_1/. Python panels (1I-1L): Figure_1.py.
source("functions/R_functions.R")   # libraries, data_folder, generate_dotplot
source("functions/paper_plots.R")   # dotplot_bb, load_once, to_png, run_panels
FIG <- "figures/Figure_1"; dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
ALL <- paste0(data_folder, "thyroid_cancer_all_cells.h5ad")               # all thyroid cells (365,272)
EPI <- "data/revisions/epithelial_scsn_scvi_v5/epithelial_scsn_annotated2.h5ad"  # epithelial object (epi_v5)

lineage_lv  <- c('T_cells', 'NK_cells', 'B_cells', 'Plasma_cells', 'Myeloid_cells', "Epithelial_cells",
                 "Vascular_endothelial_cells", "Lymphatic_endothelial_cells", "Fibroblasts")
lineage_col <- c('#ffb703', "#9dd076", "#c65ccd", '#c1121f', '#3bceac', '#43a448', '#3bacf2', '#0a9396', '#bf6535', "#ff87ab")
clust_lv  <- c("Thyrocytes", "Mesenchymal_dediff", "ISG_high", "Squamous_transdiff", "Mesenchymal_dediff_cycling")
clust_col <- c(Thyrocytes = "#f05006", Mesenchymal_dediff = "#fca00c", ISG_high = "#ce763b",
               Squamous_transdiff = "#40916c", Mesenchymal_dediff_cycling = "#473335")
cond_lv <- c("healthy", "PTC", "ATC")
noital_ax <- theme(text = element_text(face = "plain"), axis.title = element_text(face = "plain"),
                   legend.text = element_text(face = "plain"), legend.title = element_text(face = "plain"),
                   plot.title = element_text(face = "plain"))

epi_meta <- function(){
  data <- load_once(EPI)
  m <- data$obs; m$UMAP1 <- data$obsm$X_umap[, 1]; m$UMAP2 <- data$obsm$X_umap[, 2]
  m$epi_v5_annot <- factor(as.character(m$epi_v5_annot), levels = clust_lv)
  m$condition <- factor(as.character(m$condition), levels = cond_lv)
  m
}

## ---- 1C: cells per study and patient composition (by diagnosis) of each study
fig1C <- function(){
  meta_data <- load_once(ALL)$obs
  p <- ggplot(meta_data, aes(x = source)) + geom_bar() + scale_y_log10(breaks = c(1e1, 1e2, 1e3, 1e4, 1e5)) +
    theme_classic() + xlab("Tissue Group") + ylab("Log10 Cell Count") + ggtitle("Sample Count per Tissue Group (log10)")
  ggsave(file.path(FIG, "Fig1C_cells_per_study.pdf"), p, width = 5, height = 5)
  p <- ggplot(meta_data %>% select(source, sample, condition) %>% unique(), aes(x = source, fill = condition)) +
    geom_bar(position = "fill") + theme_classic() + ylab("Proportion") + xlab("Disease") + ggtitle("Source Composition by Disease")
  ggsave(file.path(FIG, "Fig1C_patients_per_study.pdf"), p, width = 5, height = 5)
}

## ---- 1D: UMAP of all thyroid cells, coloured by major lineage
fig1D <- function(){
  data <- load_once(ALL); meta_data <- data$obs
  meta_data$UMAP1 <- data$obsm$X_umap[, 1]; meta_data$UMAP2 <- data$obsm$X_umap[, 2]
  meta_data$cell_type <- factor(meta_data$cell_type, levels = lineage_lv)
  p <- ggplot(data = meta_data, aes(x = UMAP1, y = UMAP2, color = cell_type)) + scale_color_manual(values = lineage_col) +
    rasterize(geom_point(size = 0.0005, alpha = 0.6, shape = 16)) + theme_classic(base_size = 20) + theme(axis.text = element_blank())
  ggsave(file.path(FIG, "Fig1D_lineage_UMAP.pdf"), p, width = 12, height = 8, dpi = 1000, bg = "transparent")
}

## ---- 1E: canonical lineage markers
fig1E <- function(){
  data <- load_once(ALL)
  genes_of_interest <- rev(c("PTPRC", "CD3E", "KLRD1", "FCGR3A", "MS4A1", "MZB1", "JCHAIN", "CD68", "CD14", "FCER1G", "EPCAM",
                             "KRT18", "CDH1", "VWF", "PECAM1", "LYVE1", "PROX1", "FAP", "COL1A1"))
  data$obs$cell_type <- factor(data$obs$cell_type, levels = lineage_lv)
  generate_dotplot(data, genes = genes_of_interest, group_var = "cell_type",
                   save_name = file.path(FIG, "Fig1E_lineage_marker_dotplot.pdf"), width = 4, height = 6)
}

## ---- 1F: UMAP of epithelial cells, coloured by subset
fig1F <- function(){
  m <- epi_meta()
  p <- ggplot(m, aes(UMAP1, UMAP2, color = epi_v5_annot)) + scale_color_manual(values = clust_col, name = "cluster") +
    rasterise(geom_point(size = 0.1, alpha = 0.8, shape = 16), dpi = 600) + theme_classic(base_size = 20) + noital_ax +
    theme(axis.text = element_blank(), axis.ticks = element_blank())
  f <- file.path(FIG, "Fig1F_epithelial_UMAP.pdf")
  ggsave(f, p, width = 10, height = 7, dpi = 600, bg = "transparent"); to_png(f, 130)
}

## ---- 1G: epithelial subset markers (scaled 0-1 per gene)
fig1G <- function(){
  data <- load_once(EPI); data$obs$epi_v5_annot <- factor(as.character(data$obs$epi_v5_annot), levels = clust_lv)
  mk <- c("EPCAM","CDH1","TG","TSHR","PAX8","TPO","FN1","KRT8","KRT18","KRT19","ISG15","IFI27","S100A2","KRT17","TOP2A","MKI67")
  dotplot_bb(data, mk, "epi_v5_annot", rev(clust_lv), file.path(FIG, "Fig1G_epithelial_marker_dotplot.pdf"),
             width = 8, height = 3, transpose = TRUE, gene_levels = mk, scale01 = TRUE)
}

## ---- 1H: epithelial subset composition of each diagnosis
fig1H <- function(){
  m <- epi_meta()
  p <- ggplot(m, aes(condition, fill = epi_v5_annot)) + geom_bar(position = "fill") +
    scale_fill_manual(values = clust_col, name = "cluster") + coord_flip() + scale_x_discrete(limits = rev(cond_lv)) +
    theme_classic(base_size = 14) + ylab("% of condition's cells") + xlab("") + noital_ax
  f <- file.path(FIG, "Fig1H_condition_composition.pdf")
  ggsave(f, p, width = 7, height = 3); to_png(f, 130)
}

run_panels(list("1C" = fig1C, "1D" = fig1D, "1E" = fig1E, "1F" = fig1F, "1G" = fig1G, "1H" = fig1H))
