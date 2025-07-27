library(tidyverse)
library(DESeq2)
library(ggplot2)
library(glue)
library(ggrepel)
library(ggpubr)
library(rstatix)
library(anndata)
library(readxl)
library(ggrastr)
library(ggtree)
library(castor)
library(limma)

# library(ComplexHeatmap)
# library(speckle)
# library(limma)
# library(rhdf5)
# library(scales)
#
# library(Matrix)
# library(ggplot2)
# library(pheatmap)
# library(dplyr)
# library(data.table)
# library(data.table)
# library(ggrastr)
# library(dplyr)
# library(tidyverse)
# library(ggrastr)
# library(anndata)
#
# library(dplyr)
# library(tidyverse)
# library(DESeq2)
# library(ggplot2)
# library(glue)
# library(ggrepel)
# library(ggpubr)
# library(rstatix)
# library(speckle)
# library(limma)
# library(rhdf5)
# library(anndata)
# library(scales)
# library(ggrastr)
# library(ComplexHeatmap)


data_folder<- '/projects/home/adey01/projects/CAR_Surface_Target/paper_dump/'

generate_dotplot <- function(data, genes, group_var, min_expr = 0, save_name, width, height,
                             transpose = FALSE, color_list =c("#ffffff","#febd68","#9d0208")) {
  expr_mat <- as.matrix(data$X[, genes])
  meta <- data$obs
  meta$cell_id <- rownames(meta)
  expr_df <- as.data.frame(expr_mat)
  expr_df$cell_id <- rownames(expr_df)

  long_df <- expr_df %>%
    pivot_longer(cols = all_of(genes), names_to = "gene", values_to = "expr") %>%
    left_join(meta[, c("cell_id", group_var)], by = "cell_id")

  dot_data <- long_df %>%
    group_by(gene, !!sym(group_var)) %>%
    summarise(
      pct_expr = mean(expr > min_expr) * 100,
      avg_expr = mean(expr[expr>min_expr]),
      .groups = "drop"
    ) %>%
    mutate(avg_expr = ifelse(is.na(avg_expr), 0, avg_expr)) %>%
    mutate(gene = factor(gene, levels = genes)) %>%
    arrange(gene)

  max_val <- max(dot_data$avg_expr)
  midpoint_val <- max_val / 2

  if (transpose) {
    p <- ggplot(dot_data, aes_string(x = "gene", y = group_var)) +
      geom_point(aes(size = pct_expr, color = avg_expr)) +
      scale_color_gradient2(low = color_list[1], mid = color_list[2], high = color_list[3],
                            midpoint = midpoint_val, limits = c(0, max_val)) +
      theme_classic() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  } else {
    p <- ggplot(dot_data, aes_string(x = group_var, y = "gene")) +
      geom_point(aes(size = pct_expr, color = avg_expr)) +
      scale_color_gradient2(low = color_list[1], mid = color_list[2], high = color_list[3],
                            midpoint = midpoint_val, limits = c(0, max_val)) +
      theme_classic() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  }

  ggsave(save_name, p, width = width, height = height, dpi = 800)
}


plot_gene_expression_umap <- function(data, genes, output_path) {
  expr_matrix <-  data$X[, data$var_names %in% genes]
  expr_df <- as.data.frame(as.matrix(expr_matrix))
  expr_df$cell_id <- rownames(expr_df)

  umap_df <- data.frame(data$obsm[["X_umap"]])
  colnames(umap_df) <- c("x", "y")
  umap_df$cell_id <- rownames(expr_df)

  long_df <- expr_df %>%
    pivot_longer(-cell_id, names_to = "gene", values_to = "expression") %>%
    left_join(umap_df, by = "cell_id")

  annotations <- long_df %>%
    group_by(gene) %>%
    summarise(
      n_cells = sum(expression > 0),
      pct_cells = round(100 * mean(expression > 0), 2),
      label = paste0(n_cells, " cells\n(", pct_cells, "%)")
    )

  long_df <- left_join(long_df, annotations, by = "gene")

  p <- ggplot(long_df, aes(x = x, y = y, color = expression)) +
    rasterise(geom_point(shape = 16, size = 0.5), dpi = 300) +
    scale_color_gradientn(colors = c("#dcdcdd", "#702279")) +
    facet_wrap(~ gene, scales = "free", ncol = 3, nrow = ceiling(length(genes) / 3)) +
    geom_text(
      data = annotations,
      inherit.aes = FALSE,
      aes(x = min(long_df$x), y = min(long_df$y), label = label),
      hjust = 0, vjust = 0, size = 5, fontface = "italic"
    ) +
    theme_classic(base_size = 15) +
    theme(
      strip.text = element_text(size = 10),
      legend.position = "bottom",
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_blank()
    )

  ggsave(output_path, p, width = 12, height = 4 * ceiling(length(genes) / 3), dpi = 600)
}