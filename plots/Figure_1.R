

setwd(data_folder)

data<- read_h5ad("healthy_atlas.h5ad")
meta_data<- data$obs

tissue_groups <- c(
    "Liver", "Kidney", "Pancreas", "Heart", "Brain", "Adrenal_gland", "Thyroid_gland",
    "Skin", "Esophagus", "Trachea", "Lung", "Tongue", "Eye", "Serous_membranes",
    "Mammary", "Salivary_gland", "Stomach", "Small_intestine", "Large_intestine",
    "Gallbladder", "Bladder", "Ureter", "Uterus", "Fallopian_tube", "Prostate", "Muscle",
    "Fat", "Vasculature", "Bone_marrow", "Spleen", "Lymph_node", "Thymus", "Blood"
)


meta_data$broad_categories <- factor(meta_data$broad_categories, levels = tissue_groups)


ggplot(meta_data, aes(x = broad_categories)) +
  geom_bar() +
  scale_y_log10(breaks = c(1e1, 1e2, 1e3, 1e4, 1e5)) +
  theme_classic() +
  xlab("Tissue Group") +
  ylab("Log10 Cell Count") +
  ggtitle("Sample Count per Tissue Group (log10)")

ggsave('Fig_1C_tissue_type_comps.pdf', width=25, height=5)

###############
data<- read_h5ad('thyroid_cancer_all_cells.h5ad')

meta_data <- data$obs

ggplot(meta_data, aes(x = source)) +
  geom_bar() +
  scale_y_log10(breaks = c(1e1, 1e2, 1e3, 1e4, 1e5)) +
  theme_classic() +
  xlab("Tissue Group") +
  ylab("Log10 Cell Count") +
  ggtitle("Sample Count per Tissue Group (log10)")

ggsave('Fig_1D_thyroid_data_dataset_comps.pdf', width=5, height=5)

ggplot(meta_data %>% select(source, sample, condition) %>% unique(), aes(x = source, fill = condition)) +
  geom_bar(position = "fill") +
  theme_classic() +
  ylab("Proportion") +
  xlab("Disease") +
  ggtitle("Source Composition by Disease")

ggsave('Fig_1D_thyroid_data_dataset_patient_comps.pdf', width=5, height=5)

meta_data$UMAP1 <- data$obsm$X_umap[,1]
meta_data$UMAP2 <- data$obsm$X_umap[,2]

meta_data$cell_type<- factor(meta_data$cell_type, levels= c('T_cells', 'NK_cells', 'B_cells',
                                                      'Plasma_cells', 'Myeloid_cells', "Epithelial_cells",
                                                            "Vascular_endothelial_cells", "Lymphatic_endothelial_cells", "Fibroblasts"))

cluster_colors<- c( '#ffb703',  "#9dd076", "#c65ccd", '#c1121f','#3bceac', '#43a448', '#3bacf2', '#0a9396', '#bf6535', "#ff87ab")
p <- ggplot(data=meta_data, aes(x=UMAP1, y=UMAP2, color=cell_type)) +
  scale_color_manual(values = cluster_colors)+
  rasterize(geom_point(size=0.0005, alpha=0.6, shape=16)) +
  theme_classic(base_size=20) +
  theme(axis.text = element_blank())

ggsave(filename = "Fig_1E_thyroid_data_cell_type_UMAP.pdf", plot = p,
       width =12, height = 8, dpi = 1000, bg = "transparent")


##########################

genes_of_interest <- rev(c("PTPRC", "CD3E", "KLRD1", "FCGR3A", "MS4A1", "MZB1", "JCHAIN", "CD68", "CD14","FCER1G", "EPCAM", "KRT18", "CDH1",
                            "VWF", "PECAM1", "LYVE1", "PROX1", "FAP", "COL1A1"))
data$obs$cell_type<- factor(data$obs$cell_type, levels= c('T_cells', 'NK_cells', 'B_cells',
                                                      'Plasma_cells', 'Myeloid_cells', "Epithelial_cells",
                                                            "Vascular_endothelial_cells", "Lymphatic_endothelial_cells", "Fibroblasts"))

generate_dotplot(data, genes = genes_of_interest, group_var = "cell_type", save_name= 'Fig_1E_thyroid_data_cell_type_marker_genes.pdf', width=4, height=6)


##################################################################################
data<- read_h5ad('thyroid_cancer_epithelial_cells.h5ad')

meta_data <- data$obs


meta_data$UMAP1 <- data$obsm$X_umap[,1]
meta_data$UMAP2 <- data$obsm$X_umap[,2]

meta_data$cell_type <- as.character(meta_data$cell_type)
meta_data$source<- factor(meta_data$source, levels= rev(c('PW_NC_Progression', 'HL_SA_Dediff', 'RM_internal',
                                                      'LL_JCI_Transformation', 'YT_Fr_Ecosystems')))

dataset_colors <- c("#b23a48", "#62b6cb", "#f36e98", "#78b177", "#9862a2")

cluster_colors<- c("#f05006", "#40916c", "#fca00c", '#ce763b', '#473335')


p <- ggplot(data=meta_data, aes(x=UMAP1, y=UMAP2, color=cell_type)) +
  scale_color_manual(values = cluster_colors)+
  rasterize(geom_point(size=0.1, alpha=0.8, shape=16)) +
  theme_classic(base_size=20) +
  theme(axis.text = element_blank())

ggsave(filename = "Fig_1F_thyroid_epi_data_cell_type_UMAP.pdf", plot = p,
       width = 10, height = 7, dpi = 600, bg = "transparent")


ggplot(meta_data, aes(x = condition, fill = cell_type)) +
  geom_bar(position = "fill") +
  theme_classic() +
  ylab("Proportion") +
  xlab("Disease") +
  ggtitle("Source Composition by Disease")+
  facet_grid(. ~ condition, scales = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave('Fig_1F_thyroid_epi_data_condition_cell_type_comps.pdf', width=15, height=5)


data_temp<- data[data$obs$cell_type != 'Doublets']
genes_of_interest<- c("EPCAM","PAX8", "TG", "TSHR", "TPO", "DUSP6", "MDK", "FN1", "S100A4", "TGFB1", "MMP14",  "COL1A2","ZEB2", "VCAN" )
generate_dotplot(data_temp, genes = genes_of_interest, group_var = "condition_cell_type",
                 save_name= 'Fig_1G_thyroid_epi_data_cell_type_marker_genes.pdf', width=3.25, height=5)


########################################################################################################################
tree <- read.tree("/projects/home/adey01/projects/CAR_Surface_Target/analysis/ATC_PTC_healthy_final/epithelial_cells_r2/inferCNV/infercnv.observations_dendrogram.txt")

hc <- as.hclust(tree)
cut_point <- 50
clusters <- cutree(hc, h = cut_point)
cluster_df <- data.frame(label = tree$tip.label, cluster = as.factor(clusters))

distances <- get_all_distances_to_root(tree)
max_height <- max(distances)
hclust_max_height <- max(hc$height)
scaled_cut <-max_height-( cut_point / hclust_max_height * max_height )

p<- ggtree(tree, layout = "rectangular") %<+% cluster_df +
      geom_tippoint(aes(color = cluster), size = 1.2) +
      coord_flip() +
      geom_vline(xintercept = scaled_cut, linetype = "dashed", color = "red") +
      theme_tree2() +
      theme(legend.position = "right")

ggsave("Fig_1H_inferCNV_tree.pdf", plot=p)

tip_order <- tree$tip.label
cell_bar <- meta_data %>%
  mutate(label = rownames(meta_data)) %>%
  filter(label %in% tip_order) %>%
  select(label, cell_type)
cell_bar$label <- factor(cell_bar$label, levels = rev(tip_order))

p_celltype <- ggplot(cell_bar, aes(y = label, x = 1, fill = cell_type)) +
  geom_tile() +
  scale_y_discrete(limits = rev(tip_order)) +  # match tree tip order
  theme_void() +
  theme(legend.position = "right") +
  guides(fill = guide_legend(title = "Cell Type"))

ggsave(filename = "Fig_1H_inferCNV_cell_type_bar.pdf", plot = p_celltype,
       width = 3, height = 10, dpi = 600, bg = "transparent")


####################################################################################################################
