## inferCNV step 3: heatmap with hierarchical clustering of all ATC observations (Supp. Fig. 2I) and the newick
## dendrogram (write_phylo) used for the subset colour bar in plots/Supp_Fig_2/Supp_Fig_2.R.
## Run from the repository root: Rscript analysis/infercnv/infercnv_replot_hcl.R
suppressMessages(library(infercnv))
IN  <- "data/infercnv"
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
cat("[DONE] ->", OUT, "\n")
