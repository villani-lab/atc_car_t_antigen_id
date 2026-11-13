## Build inferCNV inputs from epi_v5 (adapted from adey01 prep). Obs = ATC epi_v5 cells,
## Ref = healthy epi_v5 cells (subsampled). Raw counts, grouped by condition.
suppressMessages({library(anndata); library(Matrix); library(tidyverse)})
V5   <- "data/revisions/epithelial_scsn_scvi_v5"
OUT  <- "data/infercnv_v5"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
N_HEALTHY <- 3000

all_data <- read_h5ad(file.path(V5, "epithelial_scsn_annotated2.h5ad"))
obs <- all_data$obs
grp <- as.character(obs$condition)                       # ATC / PTC / healthy
cells_atc <- rownames(obs)[grp == "ATC"]
set.seed(1)
h_all <- rownames(obs)[grp == "healthy" & as.character(obs$source) != "RM_internal"]  # drop RM_internal healthy
cells_h <- sample(h_all, min(N_HEALTHY, length(h_all)))
keep <- c(cells_atc, cells_h)
cat("[inputs] ATC obs:", length(cells_atc), " healthy ref:", length(cells_h), " total:", length(keep), "\n")

raw <- all_data$raw$X                                     # cells x genes (raw counts, sparse)
gn  <- all_data$raw$var_names; if (is.null(gn)) gn <- rownames(all_data$raw$var)
rownames(raw) <- all_data$obs_names; colnames(raw) <- gn
sub <- raw[keep, ]                                        # subset cells
counts_genes_x_cells <- t(sub)                            # genes x cells
saveRDS(counts_genes_x_cells, file.path(OUT, "epithelial_v5_for_inferCNV.rds"))
cat("[inputs] counts matrix genes x cells:", nrow(counts_genes_x_cells), "x", ncol(counts_genes_x_cells), "\n")

annot <- data.frame(infer_cnv_group = grp[match(keep, rownames(obs))], row.names = keep)
write.table(annot, file.path(OUT, "epithelial_v5_for_inferCNV_annotation.txt"),
            row.names = TRUE, col.names = FALSE, sep = "\t", quote = FALSE)
cat("[inputs] annotation groups:\n"); print(table(annot$infer_cnv_group))
cat("[DONE inputs]\n")
