## Re-plot the inferCNV heatmap with HIERARCHICAL clustering of observations + write the newick
## dendrogram (write_phylo=TRUE) so Fig1H sidebar can read.tree() it and the heatmap is hclust-ordered.
suppressMessages(library(infercnv))
IN  <- "data/infercnv_v5"
OBJ <- readRDS(file.path(IN, "run", "run.final.infercnv_obj"))
OUT <- file.path(IN, "run_hcl"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
plot_cnv(OBJ,
         out_dir = OUT,
         cluster_by_groups = FALSE,     # hclust ALL observations into one dendrogram
         write_phylo = TRUE,            # <-- writes infercnv.observations_dendrogram.txt (newick)
         hclust_method = "ward.D2",
         output_filename = "infercnv",
         x.center = 1,
         color_safe_pal = FALSE,
         useRaster = TRUE)
cat("[DONE replot hcl] ->", OUT, "\n")
