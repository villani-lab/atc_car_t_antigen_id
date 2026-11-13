## Run inferCNV on epi_v5 cells. Obs = ATC, ref = healthy. Single dendrogram over all ATC
## observations -> infercnv.observations_dendrogram.txt for the Fig1H sidebar (perfect match).
suppressMessages(library(infercnv))
IN  <- "data/infercnv_v5"
OUT <- file.path(IN, "run"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

counts <- readRDS(file.path(IN, "epithelial_v5_for_inferCNV.rds"))     # genes x cells (sparse)
if (!is.matrix(counts) && !is.data.frame(counts)) counts <- as.matrix(counts)  # infercnv needs base matrix
storage.mode(counts) <- "integer"
cat("[run] counts:", nrow(counts), "genes x", ncol(counts), "cells  class:", class(counts)[1], "\n")

infercnv_obj <- CreateInfercnvObject(
  raw_counts_matrix = counts,
  annotations_file  = file.path(IN, "epithelial_v5_for_inferCNV_annotation.txt"),
  gene_order_file   = file.path(IN, "hg38_gencode_v27.txt"),
  ref_group_names   = c("healthy"))

infercnv_obj <- infercnv::run(
  infercnv_obj,
  cutoff = 0.1,                 # 10x/droplet
  out_dir = OUT,
  cluster_by_groups = FALSE,    # one dendrogram over all ATC observations
  denoise = TRUE,
  HMM = FALSE,
  num_threads = 8,
  no_prelim_plot = TRUE)
cat("[DONE run] ->", OUT, "\n")
