

setwd(data_folder)

df<- read.csv("PTC_final_results.csv")

df<- df %>% filter(log2FoldChange>0)
df$highlight <- "grey"
df$highlight[df$percent_non_zero_cells > 20 & df$log2FoldChange > 3] <- "#f15a29"
df$highlight[df$percent_non_zero_cells > 20 & df$log2FoldChange > 3 & df$surface_coding == TRUE] <- "#8dc63f"

df$label <- ifelse(df$gene %in% df$gene[df$percent_non_zero_cells > 20 & df$log2FoldChange > 3 & df$surface_coding == TRUE], df$gene, NA)

ggplot(df, aes(x = percent_non_zero_cells, y = log2FoldChange)) +
  geom_point(aes(color = highlight)) +
  scale_color_identity() +
  geom_hline(yintercept = 3, linetype = "dashed", color = "black") +
  geom_vline(xintercept = 20, linetype = "dashed", color = "black") +
  geom_label_repel(aes(label = label), max.overlaps = Inf, force=20) +
  theme_classic() +
  xlab("Malignant or EMT Cells") +
  ylab("log2 Fold Change") +
  ggtitle("Gene Expression Dotplot")

ggsave(filename = "Supp_2A_PTC_LFC_dotplot.pdf",
       width = 4, height = 4, dpi = 600, bg = "transparent")
##########################################

data<- read_h5ad("healthy_atlas.h5ad")
meta_data<- data$obs
tissue_groups <- c(
    "Liver", "Kidney", "Pancreas", "Heart", "Brain", "Adrenal_gland", "Thyroid_gland",
    "Skin", "Esophagus", "Trachea", "Lung", "Tongue", "Eye", "Serous_membranes",
    "Mammary", "Salivary_gland", "Stomach", "Small_intestine", "Large_intestine",
    "Gallbladder", "Bladder", "Ureter", "Uterus", "Fallopian_tube", "Prostate", "Muscle",
    "Fat", "Vasculature", "Bone_marrow", "Spleen", "Lymph_node", "Thymus", "Blood"
)

data$obs$broad_categories<- factor(data$obs$broad_categories, levels= tissue_groups)


genes_of_interest <- rev(c("DCSTAMP","GABRB2", "IGSF1", "CLDN16",  "TSHR", "DUOX2", "SLC34A2", "MUC15", "B2M", "ACTB", "GAPDH"))
generate_dotplot(data, genes = genes_of_interest, group_var = "broad_categories", save_name= 'Supp_Fig_2C_PTC_healthy_atlas_top_hits_dotplot.pdf', width=8, height=3)

#######

data<- read_h5ad("healthy_immune_atlas.h5ad")
meta_data<- data$obs

data$obs$broad_categories<- factor(data$obs$broad_categories, levels= c("T cells","NK cells", "B cells", "Plasma cells",
                                                                        "Monocytes_Macrophages", "Dendritic cells",  "Neutrophils",
                                                                        "Mast cells","Erythroid cells", "Stem and Progenitor cells"))

genes_of_interest <- rev(c("DCSTAMP","GABRB2", "IGSF1", "CLDN16",  "TSHR", "DUOX2", "SLC34A2", "MUC15" ,"PTPRC", "CD3D", "NCAM1","FCGR3A", "MS4A1", "JCHAIN", "CD14", "LYZ",   "CLEC10A", "FCER1A","MPO", "TPSAB1" ,"GYPA", "CD34"))
generate_dotplot(data, genes = genes_of_interest, group_var = "broad_categories", save_name= 'Supp_Fig_2D_PTC_healthy_immune_atlas_top_hits_dotplot.pdf', width=4, height=6)

###########
data<- read_h5ad('/projects/home/adey01/projects/CAR_Surface_Target/healthy_atlas/healthy_bulk_blood.h5ad')

genes_of_interest <- rev(c("DCSTAMP","GABRB2", "IGSF1", "CLDN16",  "TSHR", "DUOX2", "SLC34A2", "MUC15","PTPRC", "CD3D", "NCAM1","FCGR3A", "MS4A1", "JCHAIN", "CD14", "LYZ",   "CLEC10A", "FCER1A","MPO", "TPSAB1" ,"GYPA", "CD34"))
generate_dotplot(data, genes = genes_of_interest, group_var = "dataset", save_name= 'PTC_healthy_bulk_blood_top_hits_dotplot.pdf', width=3, height=8)

#############

data<- read_h5ad("/projects/home/adey01/projects/CAR_Surface_Target/analysis/ATC_PTC_healthy_final/epithelial_cells_r2/pb/epithelial_cells_r2_final.h5ad")
data<- data[data$obs$condition=='PTC',]
generate_dotplot(data, genes = c("CLDN16", "DCSTAMP", "DUOX2", "GABRB2", "IGSF1", "MUC15", "SLC34A2", "TSHR"), group_var = "sample", save_name= 'PTC_per_patient_top_hits_dotplot.pdf', width=8, height=6)
#####################
