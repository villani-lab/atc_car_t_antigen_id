## inferCNV step 1: inputs. Observations = ATC epithelial cells; reference = 3,000 healthy epithelial cells from
## single-cell libraries (random subsample). Raw counts, grouped by condition.
## Run from the repository root: Rscript analysis/infercnv/infercnv_build_inputs.R
suppressMessages({library(anndata); library(Matrix); library(tidyverse)})
OUT  <- "data/infercnv"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
N_HEALTHY <- 3000

all_data <- read_h5ad("data/epithelial_cells.h5ad")
obs <- all_data$obs
grp <- as.character(obs$condition)                       # ATC / PTC / healthy
cells_atc <- rownames(obs)[grp == "ATC"]
set.seed(1)
h_all <- rownames(obs)[grp == "healthy" & as.character(obs$source) != "RM_internal"]  # single-cell libraries only
cells_h <- sample(h_all, min(N_HEALTHY, length(h_all)))
keep <- c(cells_atc, cells_h)
cat("[inputs] ATC obs:", length(cells_atc), " healthy ref:", length(cells_h), " total:", length(keep), "\n")

raw <- all_data$layers[["counts"]]                         # cells x genes (raw counts, sparse)
gn  <- all_data$var_names
rownames(raw) <- all_data$obs_names; colnames(raw) <- gn
sub <- raw[keep, ]                                        # subset cells
counts_genes_x_cells <- t(sub)                            # genes x cells
saveRDS(counts_genes_x_cells, file.path(OUT, "epithelial_for_inferCNV.rds"))
cat("[inputs] counts matrix genes x cells:", nrow(counts_genes_x_cells), "x", ncol(counts_genes_x_cells), "\n")

annot <- data.frame(infer_cnv_group = grp[match(keep, rownames(obs))], row.names = keep)
write.table(annot, file.path(OUT, "epithelial_for_inferCNV_annotation.txt"),
            row.names = TRUE, col.names = FALSE, sep = "\t", quote = FALSE)
cat("[inputs] annotation groups:\n"); print(table(annot$infer_cnv_group))
cat("[DONE inputs]\n")
