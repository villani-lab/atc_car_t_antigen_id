
setwd(data_folder)

data<- read_h5ad("healthy_atlas.h5ad")
meta_data<- data$obs

tissue_groups <- c(
    "Liver",
    "Kidney",
    "Pancreas",
    "Heart",
    "Brain",
    "Adrenal_gland",
    "Thyroid_gland",
    "Skin",
    "Esophagus",
    "Trachea",
    "Lung",
    "Tongue",
    "Eye",
    "Serous_membranes",
    "Mammary",
    "Salivary_gland",
    "Stomach",
    "Small_intestine",
    "Large_intestine",
    "Gallbladder",
    "Bladder",
    "Ureter",
    "Uterus",
    "Fallopian_tube",
    "Prostate",
    "Muscle",
    "Fat",
    "Vasculature",
    "Bone_marrow",
    "Spleen",
    "Lymph_node",
    "Thymus",
    "Blood")


meta_data$broad_categories <- factor(meta_data$broad_categories, levels = tissue_groups)


ggplot(meta_data, aes(x = broad_categories)) +
  geom_bar() +
  scale_y_log10(breaks = c(1e1, 1e2, 1e3, 1e4, 1e5)) +
  theme_classic() +
  xlab("Tissue Group") +
  ylab("Log10 Cell Count") +
  ggtitle("Sample Count per Tissue Group (log10)")+
  facet_wrap(.~ source, nrow=3)
ggsave('Supp_Fig_1A_tissue_type_comps_by_dataset.pdf', width=25, height=8)

#
# a<-meta_data %>%
#   group_by(broad_categories) %>%
#   filter(n_distinct(source) == 3) %>%
#   distinct(broad_categories, tissue_type) %>%
#   group_by(broad_categories) %>%
#   summarise(tissue_types = list(unique(tissue_type)))
#
# b<-meta_data %>% select(tissue_type, source, broad_categories,annotation) %>%
#   filter(broad_categories %in% c("Heart", "Lung", "Prostate", "Muscle")) %>% unique()
#
#
# c<- meta_data %>% select(tissue_type, source, broad_categories,annotation) %>%
#   filter(broad_categories %in% c("Heart")) %>% unique() %>% group_by(source) %>%
#   summarise(annotations = list(unique(annotation)))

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
                 save_name= 'Supp_1C_HA_Heart_smooth_muscle.pdf', width=4, height=2, transpose=TRUE)

data_temp<- data[data$obs$annotation %in% cell_type_triplets$vascular_endothelial,]
data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$vascular_endothelial)
generate_dotplot(data_temp, genes = cell_type_markers$vascular_endothelial, group_var = "annotation",
                 save_name= 'Supp_1C_HA_Heart_vascular_endothelial.pdf', width=4.5, height=2, transpose=TRUE)

data_temp<- data[data$obs$annotation %in% cell_type_triplets$fibroblasts,]
data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$fibroblasts)
generate_dotplot(data_temp, genes = cell_type_markers$fibroblasts, group_var = "annotation",
                 save_name= 'Supp_1C_HA_Heart_fibroblasts.pdf', width=4.5, height=2, transpose=TRUE)

data_temp<- data[data$obs$annotation %in% cell_type_triplets$cardiomyocytes,]
data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$cardiomyocytes)
generate_dotplot(data_temp, genes = cell_type_markers$cardiomyocytes, group_var = "annotation",
                 save_name= 'Supp_1C_HA_Heart_cardiomyocytes.pdf', width=4, height=2, transpose=TRUE)

########################################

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
                 save_name= 'Supp_1B_HA_Lung_pneu.pdf', width=4, height=2, transpose=TRUE)

data_temp<- data[data$obs$annotation %in% cell_type_triplets$smooth_muscle,]
data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$smooth_muscle)
generate_dotplot(data_temp, genes = cell_type_markers$smooth_muscle, group_var = "annotation",
                 save_name= 'Supp_1B_HA_Lung_smooth_muscle.pdf', width=4, height=2, transpose=TRUE)

data_temp<- data[data$obs$annotation %in% cell_type_triplets$basal_epithelial,]
data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$basal_epithelial)
generate_dotplot(data_temp, genes = cell_type_markers$basal_epithelial, group_var = "annotation",
                 save_name= 'Supp_1B_HA_Lung_basal_epithelial.pdf', width=4, height=2, transpose=TRUE)

data_temp<- data[data$obs$annotation %in% cell_type_triplets$fibroblasts,]
data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$fibroblasts)
generate_dotplot(data_temp, genes = cell_type_markers$fibroblasts, group_var = "annotation",
                 save_name= 'Supp_1B_HA_Lung_fibroblasts.pdf', width=5, height=2, transpose=TRUE)

############################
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
                 save_name= 'Supp_1D_HA_Musc_satellite_cells.pdf', width=4.5, height=2, transpose=TRUE)


data_temp<- data[data$obs$annotation %in% cell_type_triplets$smooth_muscle,]
data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$smooth_muscle)
generate_dotplot(data_temp, genes = cell_type_markers$smooth_muscle, group_var = "annotation",
                 save_name= 'Supp_1D_HA_Musc_smooth_muscle.pdf', width=3.5, height=2, transpose=TRUE)

data_temp<- data[data$obs$annotation %in% cell_type_triplets$endothelial_vascular,]
data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$endothelial_vascular)
generate_dotplot(data_temp, genes = cell_type_markers$endothelial_vascular, group_var = "annotation",
                 save_name= 'Supp_1D_HA_Musc_endothelial_vascular.pdf', width=4.5, height=2, transpose=TRUE)


data_temp<- data[data$obs$annotation %in% cell_type_triplets$endothelial_lymphatic,]
data_temp$obs$annotation <- factor(data_temp$obs$annotation, levels = cell_type_triplets$endothelial_lymphatic)
generate_dotplot(data_temp, genes = cell_type_markers$endothelial_lymphatic, group_var = "annotation",
                 save_name= 'Supp_1D_HA_Musc_endothelial_lymphatic.pdf', width=4.5, height=2, transpose=TRUE)


##########################################################
data<- read_h5ad('thyroid_cancer_all_cells.h5ad')

meta_data <- data$obs
meta_data$UMAP1 <- data$obsm$X_umap[,1]
meta_data$UMAP2 <- data$obsm$X_umap[,2]
meta_data$source<- factor(meta_data$source, levels= c('PW_NC_Progression', 'HL_SA_Dediff', 'RM_internal',
                                                      'LL_JCI_Transformation', 'YT_Fr_Ecosystems'))

dataset_colors <- c("#b23a48", "#62b6cb", "#f36e98", "#78b177", "#9862a2")

meta_data <- meta_data %>% arrange(source)
p <- ggplot(data=meta_data, aes(x=UMAP1, y=UMAP2, color=source)) +
  scale_color_manual(values = dataset_colors)+
  rasterize(geom_point(size=0.0005, alpha=0.6, shape=16)) +
  theme_classic(base_size=20) +
  theme(axis.text = element_blank())

ggsave(filename = "Supp_Fig_1E_thyroid_data_dataset_UMAP.pdf", plot = p,
       width =15, height = 11, dpi = 1000, bg = "transparent")

ggplot(meta_data, aes(x = cell_type, fill = source)) +
  scale_fill_manual(values = dataset_colors) +
  geom_bar(position = "fill") +
  theme_classic() +
  ylab("Proportion") +
  xlab("Disease") +
  ggtitle("Source Composition by Disease") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave('Supp_Fig_1F_thyroid_data_cell_type_dataset_comps.pdf', width=5, height=5)



ggplot(meta_data, aes(x = sample, fill = cell_type)) +
  scale_fill_manual(values = cluster_colors) +
  geom_bar(position = "fill") +
  theme_classic() +
  ylab("Proportion") +
  xlab("Disease") +
  facet_grid(. ~ condition+sample, scales = "free_x") +
  ggtitle("Source Composition by Disease") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave('Supp_Fig_1G_thyroid_data_sample_cell_type_comps.pdf', width=15, height=5)

##########################

data<- read_h5ad('thyroid_cancer_epithelial_cells.h5ad')

meta_data <- data$obs
meta_data$UMAP1 <- data$obsm$X_umap[,1]
meta_data$UMAP2 <- data$obsm$X_umap[,2]
meta_data$cell_type <- as.character(meta_data$cell_type)
meta_data$source<- factor(meta_data$source, levels= rev(c('PW_NC_Progression', 'HL_SA_Dediff', 'RM_internal',
                                                      'LL_JCI_Transformation', 'YT_Fr_Ecosystems')))

dataset_colors <- c("#b23a48", "#62b6cb", "#f36e98", "#78b177", "#9862a2")
cluster_colors<- c("#f05006", "#40916c", "#fca00c", '#ce763b', '#473335')



p <- ggplot(data=meta_data, aes(x=UMAP1, y=UMAP2, color=source)) +
  scale_color_manual(values = dataset_colors)+
  rasterize(geom_point(size=0.005, alpha=0.8, shape=16)) +
  theme_classic(base_size=20) +
  theme(axis.text = element_blank())

ggsave(filename = "Supp_Fig_1H_thyroid_epi_data_dataset_UMAP.pdf", plot = p,
       width = 10, height = 7, dpi = 600, bg = "transparent")


ggplot(meta_data, aes(x = cell_type, fill = source)) +
  geom_bar(position = "fill") +
  theme_classic() +
  ylab("Proportion") +
  xlab("Disease") +
  ggtitle("Source Composition by Disease")

ggsave('Supp_Fig_1I_thyroid_epi_data_dataset_cell_type_comps.pdf', width=5, height=5)


ggplot(meta_data, aes(x = sample, fill = cell_type)) +
  geom_bar(position = "fill") +
  theme_classic() +
  ylab("Proportion") +
  xlab("Disease") +
  ggtitle("Source Composition by Disease")+
  facet_grid(. ~ condition+sample, scales = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave('Supp_Fig_1J_thyroid_epi_data_sample_cell_type_comps.pdf', width=15, height=5)

