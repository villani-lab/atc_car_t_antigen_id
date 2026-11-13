## Supplementary Figure 1 (S1A-S1E): the Healthy Tissue Atlas (HTA). Run from the repository root:
##   Rscript plots/Supp_Fig_1/Supp_Fig_1.R           # all panels
##   Rscript plots/Supp_Fig_1/Supp_Fig_1.R S1C       # selected panels
## Writes figures/Supp_Fig_1/.
source("functions/R_functions.R")   # libraries, data_folder, generate_dotplot
source("functions/paper_plots.R")   # load_once, run_panels
FIG <- "figures/Supp_Fig_1"; dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
HA <- paste0(data_folder, "healthy_atlas.h5ad")

tissue_groups <- c("Liver", "Kidney", "Pancreas", "Heart", "Brain", "Adrenal_gland", "Thyroid_gland", "Skin", "Esophagus",
  "Trachea", "Lung", "Tongue", "Eye", "Serous_membranes", "Mammary", "Salivary_gland", "Stomach", "Small_intestine",
  "Large_intestine", "Gallbladder", "Bladder", "Ureter", "Uterus", "Fallopian_tube", "Prostate", "Muscle", "Fat",
  "Vasculature", "Bone_marrow", "Spleen", "Lymph_node", "Thymus", "Blood")

## ---- S1A: non-immune cells per tissue
figS1A <- function(){
  meta_data <- load_once(HA)$obs
  meta_data$broad_categories <- factor(meta_data$broad_categories, levels = tissue_groups)
  p <- ggplot(meta_data, aes(x = broad_categories)) + geom_bar() + scale_y_log10(breaks = c(1e1, 1e2, 1e3, 1e4, 1e5)) +
    theme_classic() + xlab("Tissue Group") + ylab("Log10 Cell Count") + ggtitle("Sample Count per Tissue Group (log10)")
  ggsave(file.path(FIG, "SuppFig1A_cells_per_tissue.pdf"), p, width = 25, height = 5)
}

## ---- S1B: non-immune cells per tissue, split by atlas
figS1B <- function(){
  meta_data <- load_once(HA)$obs
  meta_data$broad_categories <- factor(meta_data$broad_categories, levels = tissue_groups)
  p <- ggplot(meta_data, aes(x = broad_categories)) + geom_bar() + scale_y_log10(breaks = c(1e1, 1e2, 1e3, 1e4, 1e5)) +
    theme_classic() + xlab("Tissue Group") + ylab("Log10 Cell Count") + ggtitle("Sample Count per Tissue Group (log10)") +
    facet_wrap(.~ source, nrow = 3)
  ggsave(file.path(FIG, "SuppFig1B_cells_per_tissue_by_atlas.pdf"), p, width = 25, height = 8)
}

## ---- S1C: lung - marker genes of matched cell types across the three atlases
figS1C <- function(){
  data <- load_once(HA)
  cell_type_triplets <- list(type_ii_pneumocyte = c("Epithelial cell (alveolar type II)", "AT2 cell", "type ii pneumocyte"),
                             smooth_muscle = c("Pericyte/SMC", "Smooth muscle cell", "smooth muscle cell"),
                             basal_epithelial = c("Epithelial cell (basal)", "Basal cell", "basal cell"),
                             fibroblasts = c("Fibroblast I", "Fibroblast", "fibroblast"))

  cell_type_markers <- list(type_ii_pneumocyte = c("SFTPC", "SFTPB", "NAPSA", "LAMP3"),
                            smooth_muscle = c("ACTA2", "MYH11", "TAGLN", "CNN1"),
                            basal_epithelial = c("KRT5", "TP63", "KRT14", "KRT17"),
                            fibroblasts = c("DCN", "LUM", "COL1A1", "FAP", "PDGFRA", "COL3A1", "THY1", "VIM"))



  data_temp<- data[data$obs$annotation %in% cell_type_triplets$type_ii_pneumocyte,]
  data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$type_ii_pneumocyte)

  generate_dotplot(data_temp, genes = cell_type_markers$type_ii_pneumocyte, group_var = "annotation",
                   save_name= file.path(FIG, 'SuppFig1C_lung_pneu.pdf'), width=4, height=2, transpose=TRUE)

  data_temp<- data[data$obs$annotation %in% cell_type_triplets$smooth_muscle,]
  data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$smooth_muscle)
  generate_dotplot(data_temp, genes = cell_type_markers$smooth_muscle, group_var = "annotation",
                   save_name= file.path(FIG, 'SuppFig1C_lung_smooth_muscle.pdf'), width=4, height=2, transpose=TRUE)

  data_temp<- data[data$obs$annotation %in% cell_type_triplets$basal_epithelial,]
  data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$basal_epithelial)
  generate_dotplot(data_temp, genes = cell_type_markers$basal_epithelial, group_var = "annotation",
                   save_name= file.path(FIG, 'SuppFig1C_lung_basal_epithelial.pdf'), width=4, height=2, transpose=TRUE)

  data_temp<- data[data$obs$annotation %in% cell_type_triplets$fibroblasts,]
  data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$fibroblasts)
  generate_dotplot(data_temp, genes = cell_type_markers$fibroblasts, group_var = "annotation",
                   save_name= file.path(FIG, 'SuppFig1C_lung_fibroblasts.pdf'), width=5, height=2, transpose=TRUE)
}

## ---- S1D: heart
figS1D <- function(){
  data <- load_once(HA)
  cell_type_triplets <- list(
    cardiomyocytes = c("Myocyte (cardiac)", "Ventricle cardiomyocyte", "Cardiac Muscle Cells"),
    fibroblasts = c("Fibroblast I", "Fibroblast", "Cardiac Fibroblast"),
    vascular_endothelial = c("Endothelial cell (vascular) I", "Endothelial cell", "Endothelial Cells"),
    smooth_muscle = c("Pericyte/SMC I", "Smooth muscle cell", "Smooth Muscle Cells")
  )
  cell_type_markers <- list(
    cardiomyocytes = c("TNNT2", "MYH6", "ACTC1", "MYL2", "MYL7", "NKX2-5"),
    fibroblasts = c("DCN", "LUM", "COL1A1", "FAP", "PDGFRA", "COL3A1", "THY1", "VIM"),
    vascular_endothelial = c("PECAM1", "VWF", "CDH5", "TIE1", "KDR", "FLT1", "ERG", "CLDN5"),
    smooth_muscle = c("ACTA2", "TAGLN", "MYH11", "CNN1", "DES", "PDGFRB", "NOTCH3")
  )


  data_temp<- data[data$obs$annotation %in% cell_type_triplets$smooth_muscle,]
  data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$smooth_muscle)
  generate_dotplot(data_temp, genes = cell_type_markers$smooth_muscle, group_var = "annotation",
                   save_name= file.path(FIG, 'SuppFig1D_heart_smooth_muscle.pdf'), width=4, height=2, transpose=TRUE)

  data_temp<- data[data$obs$annotation %in% cell_type_triplets$vascular_endothelial,]
  data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$vascular_endothelial)
  generate_dotplot(data_temp, genes = cell_type_markers$vascular_endothelial, group_var = "annotation",
                   save_name= file.path(FIG, 'SuppFig1D_heart_vascular_endothelial.pdf'), width=4.5, height=2, transpose=TRUE)

  data_temp<- data[data$obs$annotation %in% cell_type_triplets$fibroblasts,]
  data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$fibroblasts)
  generate_dotplot(data_temp, genes = cell_type_markers$fibroblasts, group_var = "annotation",
                   save_name= file.path(FIG, 'SuppFig1D_heart_fibroblasts.pdf'), width=4.5, height=2, transpose=TRUE)

  data_temp<- data[data$obs$annotation %in% cell_type_triplets$cardiomyocytes,]
  data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$cardiomyocytes)
  generate_dotplot(data_temp, genes = cell_type_markers$cardiomyocytes, group_var = "annotation",
                   save_name= file.path(FIG, 'SuppFig1D_heart_cardiomyocytes.pdf'), width=4, height=2, transpose=TRUE)
}

## ---- S1E: skeletal muscle (the chondrocyte and mesothelial-cell dotplots of this panel are not generated here)
figS1E <- function(){
  data <- load_once(HA)
  cell_type_triplets <- list(
    smooth_muscle = c("Pericyte/SMC I", "Smooth muscle cell", "smooth muscle cell"),
    endothelial_vascular = c("Endothelial cell (vascular) I", "Endothelial cell", "endothelial cell of vascular tree"),
    satellite_cells = c("Satellite cell", "CB CD34+", "skeletal muscle satellite stem cell"),
    endothelial_lymphatic = c("Endothelial cell (lymphatic)", "Endothelial cell (APC)", "endothelial cell of lymphatic vessel"),
    mesothelial_cells = c("Endothelial cell (vascular) III", "Mesothelial cell", "mesothelial cell"))

  cell_type_markers <- list(
    smooth_muscle = c("ACTA2", "MYH11", "TAGLN", "CNN1"),
    endothelial_vascular = c("PECAM1", "VWF", "CDH5", "KDR", "FLT1"),
    satellite_cells = c("CD34", "CXCR4", "ITGB1", "CD44"),
    endothelial_lymphatic = c("PROX1", "PDPN", "LYVE1", "FLT4"),
    mesothelial_cells = c("MSLN", "WT1", "CALB2", "UPK3B")
  )

  data_temp<- data[data$obs$annotation %in% cell_type_triplets$satellite_cells,]
  data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$satellite_cells)
  generate_dotplot(data_temp, genes = cell_type_markers$satellite_cells, group_var = "annotation",
                   save_name= file.path(FIG, 'SuppFig1E_muscle_satellite_cells.pdf'), width=4.5, height=2, transpose=TRUE)


  data_temp<- data[data$obs$annotation %in% cell_type_triplets$smooth_muscle,]
  data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$smooth_muscle)
  generate_dotplot(data_temp, genes = cell_type_markers$smooth_muscle, group_var = "annotation",
                   save_name= file.path(FIG, 'SuppFig1E_muscle_smooth_muscle.pdf'), width=3.5, height=2, transpose=TRUE)

  data_temp<- data[data$obs$annotation %in% cell_type_triplets$endothelial_vascular,]
  data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$endothelial_vascular)
  generate_dotplot(data_temp, genes = cell_type_markers$endothelial_vascular, group_var = "annotation",
                   save_name= file.path(FIG, 'SuppFig1E_muscle_endothelial_vascular.pdf'), width=4.5, height=2, transpose=TRUE)


  data_temp<- data[data$obs$annotation %in% cell_type_triplets$endothelial_lymphatic,]
  data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$endothelial_lymphatic)
  generate_dotplot(data_temp, genes = cell_type_markers$endothelial_lymphatic, group_var = "annotation",
                   save_name= file.path(FIG, 'SuppFig1E_muscle_endothelial_lymphatic.pdf'), width=4.5, height=2, transpose=TRUE)
}

run_panels(list("S1A" = figS1A, "S1B" = figS1B, "S1C" = figS1C, "S1D" = figS1D, "S1E" = figS1E))
