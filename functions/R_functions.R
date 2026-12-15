## Shared R helpers for the figure scripts: libraries and the dotplot used for the lineage / atlas marker panels
## (colour = mean expression among expressing cells, size = % of cells expressing).
suppressMessages({library(tidyverse); library(anndata); library(ggrepel); library(ggrastr)})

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
