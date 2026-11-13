## Fig 1H — inferCNV cell-type sidebar, regenerated on the FRESH epi_v5 inferCNV run.
## Observations = 2601 ATC epi_v5 cells (all matched -> no Excluded). Cell order = heatmap order
## from infercnv.observation_groupings.txt so the bar aligns with infercnv.png.
suppressMessages({library(ape); library(tidyverse)})
V5   <- "data/revisions/epithelial_scsn_scvi_v5"
FIG  <- file.path(V5, "figures", "paper")
RUN  <- "data/infercnv_v5/run_hcl"   # hclust re-plot (write_phylo=TRUE)
CSV  <- "data/epi_v5_obs_annot.csv"   # obs_name, epi_v5_annot

clust_lv  <- c("Thyrocytes","Mesenchymal_dediff","ISG_high","Squamous_transdiff","Mesenchymal_dediff_cycling","Excluded")
clust_col <- c(Thyrocytes="#f05006", Mesenchymal_dediff="#fca00c", ISG_high="#ce763b",
               Squamous_transdiff="#40916c", Mesenchymal_dediff_cycling="#473335", Excluded="#d9d9d9")

# tip order = hierarchical-clustering dendrogram (matches the hclust-ordered infercnv.png)
tree <- read.tree(file.path(RUN, "infercnv.observations_dendrogram.txt"))
tip_order <- tree$tip.label
meta_data <- read.csv(CSV, row.names = 1)

cell_bar <- data.frame(label = tip_order, stringsAsFactors = FALSE)
cell_bar$cell_type <- meta_data[cell_bar$label, "epi_v5_annot"]
cell_bar$cell_type[is.na(cell_bar$cell_type)] <- "Excluded"
cat("[Fig1H] cells:", length(tip_order), " matched:", sum(cell_bar$cell_type != "Excluded"),
    " excluded:", sum(cell_bar$cell_type == "Excluded"), "\n")
cell_bar$cell_type <- factor(cell_bar$cell_type, levels = clust_lv)
cell_bar$label <- factor(cell_bar$label, levels = rev(tip_order))

p_celltype <- ggplot(cell_bar, aes(y = label, x = 1, fill = cell_type)) +
  geom_tile() +
  scale_y_discrete(limits = rev(tip_order)) +
  scale_fill_manual(values = clust_col, name = "Cell Type", drop = FALSE) +
  theme_void() + theme(legend.position = "right")

ggsave(file.path(FIG, "Fig1H_inferCNV_cell_type_bar.pdf"), p_celltype,
       width = 3, height = 10, dpi = 600, bg = "transparent")
system(paste0("pdftoppm -png -r 140 -singlefile '", file.path(FIG, "Fig1H_inferCNV_cell_type_bar"),
              ".pdf' '", file.path(FIG, "Fig1H_inferCNV_cell_type_bar"), "'"))
cat("[DONE Fig1H]\n")
