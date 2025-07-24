library(tidyverse)
library(DESeq2)
library(ggplot2)
library(glue)
library(ggrepel)
library(ggpubr)
library(rstatix)
library(speckle)
library(limma)
library(rhdf5)
library(anndata)
library(scales)
library(ggrastr)
library(ComplexHeatmap)
library(dplyr)
library(readr)
library(purrr)


setwd('/projects/home/adey01/projects/CAR_Surface_Target/final_figures')

data<- read_h5ad("/projects/home/adey01/projects/CAR_Surface_Target/healthy_atlas/healthy_atlas.h5ad")
meta_data<- data$obs

supp_1 <- meta_data %>%
  select(source, annotation, broad_categories) %>%
  group_by(source, annotation, broad_categories) %>%
  summarise(counts = n(), .groups = "drop")

write.csv(supp_1,'supp_1.csv', row.names = FALSE)

data<- read_h5ad('/projects/home/adey01/projects/CAR_Surface_Target/analysis/ATC_PTC_healthy_final/all_cells_r2/pb/all_cells_r2_final.h5ad')
meta_data <- data$obs

supp_2 <- meta_data %>%
  select(source, sample, condition) %>%
  group_by(source, sample, condition) %>%
  summarise(counts = n(), .groups = "drop")

write.csv(supp_2,'supp_2.csv', row.names = FALSE)


supp_4 <- meta_data %>%
  select(sample, cell_type) %>%
  group_by(sample) %>%
  mutate(total_cells = n(), .groups = "drop") %>%
  ungroup() %>%
  group_by(sample, cell_type) %>%
  mutate(cell_type_counts = n(), .groups = "drop")%>%
  ungroup() %>%
  mutate(percentage= (cell_type_counts/total_cells) *100)%>%
  unique()

write.csv(supp_4,'supp_4.csv', row.names = FALSE)

###################
de_res<- read.csv('/projects/home/adey01/projects/CAR_Surface_Target/analysis/ATC_PTC_healthy_final/all_cells_r2/pb/filtered_de_results.csv')

# Rename featurekey to gene
df <- de_res %>% rename(gene = featurekey)
celltype_map <- c(
  "1" = "T_cells",
  "2" = "NK_cells",
  "3" = "B_cells",
  "4" = "Plasma_cells",
  "5" = "Myeloid_cells",
  "6" = "Epithelial_cells",
  "7" = "Vascular_endothelial_cells",
  "8" = "Lymphatic_endothelial_cells",
  "9" = "Fibroblasts"
)

# Clean column names
new_names <- names(df)
for (i in names(celltype_map)) {
  new_names <- gsub(paste0("X", i, "\\."), paste0(celltype_map[i], "."), new_names)
}
df <- df %>% select(gene, all_of(names(df)[!grepl("^X10\\.", names(df))]))
names(df) <- new_names

# Collect filtered tables
filtered_tables <- map(celltype_map, function(celltype) {
  auroc_col <- paste0(celltype, ".auroc")
  logfc_col <- paste0(celltype, ".pseudobulk_log_fold_change")
  pval_col <- paste0(celltype, ".pseudobulk_p_val")

  if (all(c(auroc_col, logfc_col, pval_col) %in% names(df))) {
    subset <- df %>%
      select(gene, all_of(auroc_col), all_of(logfc_col), all_of(pval_col)) %>%
      filter(!!sym(logfc_col) > 1, !!sym(pval_col) < 0.01) %>%
      rename(!!paste0(celltype, "_gene") := gene,
             !!paste0(celltype, "_auroc") := !!sym(auroc_col),
             !!paste0(celltype, "_log2FC") := !!sym(logfc_col),
             !!paste0(celltype, "_adj_pval") := !!sym(pval_col))
    return(subset)
  } else {
    return(NULL)
  }
})

# Remove NULL entries
filtered_tables <- compact(filtered_tables)

# Pad tables to equal row count
max_rows <- max(map_int(filtered_tables, nrow))
padded_tables <- map(filtered_tables, function(tbl) {
  if (nrow(tbl) < max_rows) {
    n_missing <- max_rows - nrow(tbl)
    missing_rows <- as.data.frame(matrix(NA, nrow = n_missing, ncol = ncol(tbl)))
    colnames(missing_rows) <- colnames(tbl)
    tbl <- bind_rows(tbl, missing_rows)
  }
  return(tbl)
})

# Bind all tables side by side
final_df <- bind_cols(padded_tables)

# Write to CSV
write_csv(final_df, "supp_3.csv")

#############################

data<- read_h5ad('/projects/home/adey01/projects/CAR_Surface_Target/analysis/ATC_PTC_healthy_final/epithelial_cells_r2/pb/epithelial_cells_r2_final.h5ad')
meta_data <- data$obs



supp_5 <- meta_data %>%
  select(sample, cell_type) %>%
  group_by(sample) %>%
  mutate(total_cells = n(), .groups = "drop") %>%
  ungroup() %>%
  group_by(sample, cell_type) %>%
  mutate(cell_type_counts = n(), .groups = "drop")%>%
  ungroup() %>%
  mutate(percentage= (cell_type_counts/total_cells) *100)%>%
  unique()

write.csv(supp_5,'supp_5.csv', row.names = FALSE)

##########
de_res<- read.csv('/projects/home/adey01/projects/CAR_Surface_Target/analysis/ATC_PTC_healthy_final/epithelial_cells_r2/pb/filtered_de_results.csv')

colnames(de_res)[1]<- 'gene'

df<-de_res
celltype_map <- c(
  "1" = "Thyrocytes",
  "2" = "Dediff_thyrocytes",
  "3" = "Doublets"
)

new_names <- names(df)
for (i in names(celltype_map)) {
  new_names <- gsub(paste0("X", i, "\\."), paste0(celltype_map[i], "."), new_names)
}

names(df) <- new_names

# Collect filtered tables
filtered_tables <- map(celltype_map, function(celltype) {
  auroc_col <- paste0(celltype, ".auroc")
  logfc_col <- paste0(celltype, ".pseudobulk_log_fold_change")
  pval_col <- paste0(celltype, ".pseudobulk_p_val")

  if (all(c(auroc_col, logfc_col, pval_col) %in% names(df))) {
    subset <- df %>%
      select(gene, all_of(auroc_col), all_of(logfc_col), all_of(pval_col)) %>%
      filter(.data[[logfc_col]] > 1, .data[[pval_col]] < 0.01) %>%
      rename_with(~ paste0(celltype, "_", c("gene", "auroc", "log2FC", "adj_pval")), everything())
    return(subset)
  } else {
    return(NULL)
  }
})
# Remove NULL entries
filtered_tables <- compact(filtered_tables)

# Pad tables to equal row count
max_rows <- max(map_int(filtered_tables, nrow))
padded_tables <- map(filtered_tables, function(tbl) {
  if (nrow(tbl) < max_rows) {
    n_missing <- max_rows - nrow(tbl)
    missing_rows <- as.data.frame(matrix(NA, nrow = n_missing, ncol = ncol(tbl)))
    colnames(missing_rows) <- colnames(tbl)
    tbl <- bind_rows(tbl, missing_rows)
  }
  return(tbl)
})

# Bind all tables side by side
final_df <- bind_cols(padded_tables)

# Write to CSV
write_csv(final_df, "supp_6.csv")
