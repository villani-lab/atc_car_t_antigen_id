
setwd(data_folder)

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

ggsave(filename = "Supp_Fig_2A_thyroid_data_dataset_UMAP.pdf", plot = p,
       width =15, height = 11, dpi = 1000, bg = "transparent")

ggplot(meta_data, aes(x = cell_type, fill = source)) +
  scale_fill_manual(values = dataset_colors) +
  geom_bar(position = "fill") +
  theme_classic() +
  ylab("Proportion") +
  xlab("Disease") +
  ggtitle("Source Composition by Disease") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave('Supp_Fig_2B_thyroid_data_cell_type_dataset_comps.pdf', width=5, height=5)



ggplot(meta_data, aes(x = sample, fill = cell_type)) +
  scale_fill_manual(values = cluster_colors) +
  geom_bar(position = "fill") +
  theme_classic() +
  ylab("Proportion") +
  xlab("Disease") +
  facet_grid(. ~ condition+sample, scales = "free_x") +
  ggtitle("Source Composition by Disease") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave('Supp_Fig_2C_thyroid_data_sample_cell_type_comps.pdf', width=15, height=5)

##########################

data<- read_h5ad('thyroid_cancer_epithelial_cells.h5ad')

meta_data <- data$obs
meta_data$UMAP1 <- data$obsm$X_umap[,1]
meta_data$UMAP2 <- data$obsm$X_umap[,2]
meta_data$cell_type <- as.character(meta_data$cell_type)
meta_data$source<- factor(meta_data$source, levels= c('PW_NC_Progression', 'HL_SA_Dediff', 'RM_internal',
                                                      'LL_JCI_Transformation', 'YT_Fr_Ecosystems'))

dataset_colors <- c("#b23a48", "#62b6cb", "#f36e98", "#78b177", "#9862a2")
cluster_colors<- c("#f05006", "#40916c", "#fca00c", '#ce763b', '#473335')



p <- ggplot(data=meta_data, aes(x=UMAP1, y=UMAP2, color=source)) +
  scale_color_manual(values = dataset_colors)+
  rasterize(geom_point(size=0.005, alpha=0.8, shape=16)) +
  theme_classic(base_size=20) +
  theme(axis.text = element_blank())

ggsave(filename = "Supp_Fig_2D_thyroid_epi_data_dataset_UMAP.pdf", plot = p,
       width = 10, height = 7, dpi = 600, bg = "transparent")


ggplot(meta_data, aes(x = cell_type, fill = source)) +
  scale_fill_manual(values = dataset_colors) +
  geom_bar(position = "fill") +
  theme_classic() +
  ylab("Proportion") +
  xlab("Disease") +
  ggtitle("Source Composition by Disease")

ggsave('Supp_Fig_2E_thyroid_epi_data_dataset_cell_type_comps.pdf', width=5, height=5)


ggplot(meta_data, aes(x = sample, fill = cell_type)) +
  geom_bar(position = "fill") +
  theme_classic() +
  ylab("Proportion") +
  xlab("Disease") +
  ggtitle("Source Composition by Disease")+
  facet_grid(. ~ condition+sample, scales = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave('Supp_Fig_2F_thyroid_epi_data_sample_cell_type_comps.pdf', width=15, height=5)

################

plot_gene_expression_umap(data, genes= c("TSHR","TPO","FN1", "DUSP6"), "Supp_Fig_2G_thyroid_epi_feature_plots.pdf")