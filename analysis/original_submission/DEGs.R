# Author: Aonkon Dey
# Date: 2025-07-24
#
# Description:
#   This script performs differential expression analysis using DESeq2 between
#   healthy and thyroid cancer epithelial cells (PTC and ATC), focusing on the
#   Dysfunc_or_EMT subset. It then annotates DE genes with surfaceome predictions
#   and computes the percentage of Dysfunc_or_EMT cells expressing
#   each gene.
#
# Inputs:
#   - thyroid_cancer_epithelial_cells_w_HTA_pb.h5ad
#   - thyroid_cancer_epithelial_cells.h5ad
#   - table_S3_surfaceome.xlsx
#
# Outputs:
#   - *_DEseq2_results.csv: DE results for each condition vs healthy
#   - *_final_results.csv: Annotated DE results with surfaceome flags and expression % in cells
#
# Requirements:
#   - Load R packages from functions/R_functions.R

all_data<- read_h5ad(paste0(data_folder,"thyroid_cancer_epithelial_cells_w_HTA_pb.h5ad"))
meta_data <- all_data$obs
count_mtx <- t(all_data$X)
meta_data<- as.data.frame(meta_data)

for (condition_comparison in c('PTC', 'ATC')) {
  meta_filtered <- meta_data %>%
    filter(!(object == 'epithelial' & condition != condition_comparison)) %>%
    filter(!(object == 'epithelial' & cluster != "Dysfunc_or_EMT"))

  meta_filtered$condition <- relevel(factor(meta_filtered$condition), ref = "healthy")

  mtx <- as.matrix(count_mtx[, rownames(meta_filtered)]) + 1
  stopifnot(rownames(meta_filtered) == colnames(mtx))

  dds <- DESeqDataSetFromMatrix(countData = mtx,
                                colData = meta_filtered,
                                design = ~ condition)

  dds <- DESeq(dds)
  res <- results(dds)
  plot_data <- as.data.frame(res)
  plot_data <- plot_data[!is.na(plot_data$padj), ]
  plot_data$gene <- rownames(plot_data)

  out_path <- paste0(data_folder, resultsNames(dds)[2], "_DEseq2_results.csv")
  write_csv(plot_data, out_path)
}

############

cell_surface <- read_excel(paste0(data_folder, 'table_S3_surfaceome.xlsx'), skip = 1, col_types = "text")
cell_surface <- as.data.frame(cell_surface) %>%
  filter(`Surfaceome Label` == 'surface')

gex_data<- read_h5ad( paste0(data_folder, "thyroid_cancer_epithelial_cells.h5ad"))
counts<- gex_data$X
meta_data<- gex_data$obs

for (condition_comparison in c('PTC', 'ATC')) {
  data<- read.csv(paste0(data_folder, "condition_", condition_comparison, "_vs_healthy_DEseq2_results.csv"))
  data$surface_coding <- ifelse(data$gene %in% cell_surface$`UniProt gene`, TRUE, FALSE)

  meta_data_temp <- meta_data %>%
    filter(condition== condition_comparison & cell_type== "Dysfunc_or_EMT" )

  counts_temp<- counts[rownames(meta_data_temp), data$gene]
  n_cells <- nrow(counts_temp)
  non_zero_counts <- colSums(counts_temp > 0)
  percent_non_zero <- (non_zero_counts / n_cells) * 100

  non_zero_df <- data.frame(
    gene = names(percent_non_zero),
    percent_non_zero_cells = round(percent_non_zero, 2)
  )
  data <- merge(data, non_zero_df, by = "gene", all.x = TRUE)
  write.csv(data, paste0( data_folder, condition_comparison, '_final_results.csv'))
}

