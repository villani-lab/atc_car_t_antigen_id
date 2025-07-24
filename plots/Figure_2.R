library(tidyverse)
library(DESeq2)
library(ggplot2)
library(glue)
library(ggrepel)
library(ggpubr)
library(rstatix)
library(speckle)
library(limma)
library(rhdf5)
library(anndata)
library(scales)
library(ggrastr)
library(ComplexHeatmap)
library(Matrix)
library(anndata)

setwd(data_folder)

df<- read.csv("ATC_final_results.csv")

df<- df %>% filter(log2FoldChange>0)

df$highlight <- "grey"
df$highlight[df$percent_non_zero_cells > 20 & df$log2FoldChange > 2] <- "#f15a29"
df$highlight[df$percent_non_zero_cells > 20 & df$log2FoldChange > 2 & df$surface_coding == TRUE] <- "#8dc63f"

df$label <- ifelse(df$gene %in% df$gene[df$percent_non_zero_cells > 20 & df$log2FoldChange > 2 & df$surface_coding == TRUE], df$gene, NA)
df$label <- ifelse(df$gene %in% c("ICAM1"), df$gene, df$label)
ggplot(df, aes(x = percent_non_zero_cells, y = log2FoldChange)) +
  geom_point(aes(color = highlight)) +
  scale_color_identity() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_hline(yintercept = 2, linetype = "dashed", color = "black") +
  geom_vline(xintercept = 20, linetype = "dashed", color = "black") +
  geom_label_repel(aes(label = label), max.overlaps = Inf, force=20) +
  theme_classic() +
  xlab("Malignant or EMT Cells") +
  ylab("log2 Fold Change") +
  ggtitle("Gene Expression Dotplot")

ggsave(filename = "Fig_2A_ATC_LFC_dotplot.pdf",
       width = 4, height = 7, dpi = 600, bg = "transparent")
##########################################


data<- read_h5ad("healthy_atlas.h5ad")
meta_data<- data$obs
data$obs$broad_categories<- factor(data$obs$broad_categories, levels= tissue_groups)


genes_of_interest <- rev(c("IL13RA2", "CD70", "PTPRR", "CD68","TMEM158",  "FZD1", "MMP14", "EMP3", "B2M", "ACTB", "GAPDH"))
generate_dotplot(data, genes = genes_of_interest, group_var = "broad_categories",
                 save_name= 'Fig_2C_ATC_healthy_atlas_top_hits_dotplot.pdf', width=10, height=4)

#######

data<- read_h5ad("healthy_immune_atlas.h5ad")
meta_data<- data$obs

data$obs$broad_categories<- factor(data$obs$broad_categories, levels= c("T Cells","NK Cells", "B Cells", "Plasma cells", "Monocytes_Macrophages", "Dendritic Cells",  "Neutrophils", "Mast Cells","Erythroid Cells", "Stem and Progenitor Cells"))

genes_of_interest <- rev(c("IL13RA2", "CD70", "RTN4RL2", "PTPRR", "TMEM158",  "FZD1", "MMP14",  "CD68","TREM1","EMP3" ,"PTPRC", "CD3D", "NCAM1","FCGR3A", "MS4A1", "JCHAIN", "CD14", "LYZ",   "CLEC10A", "FCER1A","MPO", "TPSAB1" ,"GYPA", "CD34"))
generate_dotplot(data, genes = genes_of_interest, group_var = "broad_categories", save_name= 'ATC_healthy_immune_atlas_top_hits_dotplot.pdf', width=5, height=6)

###########
data<- read_h5ad('/projects/home/adey01/projects/CAR_Surface_Target/healthy_atlas/healthy_bulk_blood.h5ad')

genes_of_interest <- rev(c("IL13RA2", "CD70", "RTN4RL2", "PTPRR", "TMEM158",  "FZD1", "MMP14",  "CD68","TREM1","EMP3" ,"PTPRC", "CD3D", "NCAM1","FCGR3A", "MS4A1", "JCHAIN", "CD14", "LYZ",   "CLEC10A", "FCER1A","MPO", "TPSAB1" ,"GYPA", "CD34"))
generate_dotplot(data, genes = genes_of_interest, group_var = "dataset", save_name= 'ATC_healthy_bulk_blood_top_hits_dotplot.pdf', width=3, height=8)

#############

data<- read_h5ad("/projects/home/adey01/projects/CAR_Surface_Target/analysis/ATC_PTC_healthy_final/epithelial_cells_r2/pb/epithelial_cells_r2_final.h5ad")
generate_dotplot(data, genes = c("IL13RA2", "CD70", "RTN4RL2", "PTPRR", "TREM1", "CD68","TMEM158",  "FZD1", "MMP14", "EMP3"), group_var = "sample", save_name= 'ATC_per_patient_top_hits_dotplot.pdf', width=15, height=6)
#####################
