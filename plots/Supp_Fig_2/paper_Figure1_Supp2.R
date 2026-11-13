# Figure 1 + Supp 2 for the epi_v5 atlas. Matches repo styles (functions/R_functions.R).
suppressMessages({library(anndata); library(tidyverse); library(ggrastr); library(ggrepel)})
source("functions/R_functions.R")

V5  <- "data/revisions/epithelial_scsn_scvi_v5"
FIG <- file.path(V5, "figures", "paper"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

data <- read_h5ad(file.path(V5, "epithelial_scsn_annotated2.h5ad"))
tds  <- read.csv(file.path(V5, "figures", "TDS_singlecell_percell.csv"), row.names = 1)
data$obs$TDS_sc <- tds[rownames(data$obs), "TDS_sc"]

# ---- palettes / orders ----
clust_lv  <- c("Thyrocytes", "Squamous_transdiff", "ISG_high", "Mesenchymal_dediff", "Mesenchymal_dediff_cycling")
clust_col <- setNames(c("#f05006", "#40916c", "#fca00c", "#ce763b", "#473335"), clust_lv)
cond_lv   <- c("healthy", "PTC", "ATC")
cond_col  <- setNames(c("#4daf4a", "#377eb8", "#e41a1c"), cond_lv)
src_lv    <- c("PW_NC_Progression", "HL_SA_Dediff", "RM_internal", "LL_JCI_Transformation", "YT_Fr_Ecosystems")
src_col   <- setNames(c("#b23a48", "#62b6cb", "#f36e98", "#78b177", "#9862a2"), src_lv)

m <- data$obs
m$UMAP1 <- data$obsm$X_umap[, 1]; m$UMAP2 <- data$obsm$X_umap[, 2]
m$epi_v5_annot <- factor(as.character(m$epi_v5_annot), levels = clust_lv)
m$condition    <- factor(as.character(m$condition), levels = cond_lv)
m$source       <- factor(as.character(m$source), levels = src_lv)

## ===== FIGURE 1 =====
# 1a UMAP by cluster
p <- ggplot(m, aes(UMAP1, UMAP2, color = epi_v5_annot)) +
  scale_color_manual(values = clust_col, name = "cluster") +
  rasterise(geom_point(size = 0.1, alpha = 0.8, shape = 16), dpi = 600) +
  theme_classic(base_size = 20) + theme(axis.text = element_blank(), axis.ticks = element_blank())
ggsave(file.path(FIG, "Fig1A_epi_v5_UMAP_cluster.pdf"), p, width = 10, height = 7, dpi = 600, bg = "transparent")

# 1b per-condition composition (each condition sums to 100%), horizontal
p <- ggplot(m, aes(x = condition, fill = epi_v5_annot)) +
  geom_bar(position = "fill") + scale_fill_manual(values = clust_col, name = "cluster") +
  coord_flip() + theme_classic(base_size = 14) + ylab("% of condition's cells") + xlab("") +
  scale_x_discrete(limits = rev(cond_lv))
ggsave(file.path(FIG, "Fig1B_condition_cluster_composition.pdf"), p, width = 7, height = 3)

# 1c marker dotplot
mk <- c("EPCAM","CDH1","KRT8","KRT9","KRT19","FN1","TG","TSHR","PAX8","TPO","S100A2","KRT17","ISG15","IFI27","TOP2A","MKI67")
mk <- mk[mk %in% data$var_names]; cat("[1c genes]", paste(mk, collapse=","), "\n")
data$obs$epi_v5_annot <- factor(as.character(data$obs$epi_v5_annot), levels = clust_lv)
generate_dotplot(data, genes = mk, group_var = "epi_v5_annot",
                 save_name = file.path(FIG, "Fig1C_marker_dotplot.pdf"), width = 5, height = 6)

# 1d TDS score per cluster (single-row dotplot, color = mean TDS)
tdsm <- m %>% group_by(epi_v5_annot) %>% summarise(TDS = mean(TDS_sc), n = n())
p <- ggplot(tdsm, aes(x = epi_v5_annot, y = "TDS", color = TDS, size = n)) + geom_point() +
  scale_color_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0) +
  scale_size(range = c(6, 16)) + theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + xlab("") + ylab("")
ggsave(file.path(FIG, "Fig1D_TDS_per_cluster_dotplot.pdf"), p, width = 6, height = 2.6)

## ===== SUPP 2 =====
# S2a UMAP by source
p <- ggplot(m, aes(UMAP1, UMAP2, color = source)) +
  scale_color_manual(values = src_col, name = "source") +
  rasterise(geom_point(size = 0.1, alpha = 0.8, shape = 16), dpi = 600) +
  theme_classic(base_size = 20) + theme(axis.text = element_blank(), axis.ticks = element_blank())
ggsave(file.path(FIG, "SuppFig2A_epi_v5_UMAP_source.pdf"), p, width = 10, height = 7, dpi = 600, bg = "transparent")

# S2b per-sample composition, colored by cluster (ordered by condition)
samp_ord <- m %>% distinct(sample, condition) %>% arrange(match(condition, cond_lv), sample) %>% pull(sample)
m$sample <- factor(m$sample, levels = samp_ord)
p <- ggplot(m, aes(x = sample, fill = epi_v5_annot)) +
  geom_bar(position = "fill") + scale_fill_manual(values = clust_col, name = "cluster") +
  theme_classic(base_size = 11) + ylab("Proportion") + xlab("sample") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6))
ggsave(file.path(FIG, "SuppFig2B_per_sample_cluster_composition.pdf"), p, width = 14, height = 4)

# S2c TDS aggregate dotplot: y=condition, x=cluster, size=% of condition's cells in cluster, color=mean TDS
clust_lv <- c("Thyrocytes", "Mesenchymal_dediff", "ISG_high", "Squamous_transdiff", "Mesenchymal_dediff_cycling")
agg <- m %>% group_by(condition, epi_v5_annot) %>% summarise(TDS = mean(TDS_sc), n = n(), .groups = "drop") %>%
  group_by(condition) %>% mutate(pct = n / sum(n) * 100) %>% ungroup()
agg$epi_v5_annot <- factor(as.character(agg$epi_v5_annot), levels = clust_lv)
rng <- range(agg$TDS)
p <- ggplot(agg, aes(x = epi_v5_annot, y = condition, size = pct, fill = TDS)) +
  geom_point(shape = 21, color = "black", stroke = 0.5) +
  scale_fill_gradientn(colours = c("#053061", "white", "#b2182b"),
                       values = scales::rescale(c(rng[1], 0, rng[2])), limits = rng, name = "mean TDS") +
  scale_size(range = c(1, 14), name = "% of condition") + scale_y_discrete(limits = rev(cond_lv)) +
  theme_classic(base_size = 13) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + xlab("") + ylab("")
ggsave(file.path(FIG, "SuppFig2C_TDS_aggregate_dotplot.pdf"), p, width = 7, height = 3.2)

cat("[DONE] saved Figure 1 + Supp 2 panels to", FIG, "\n")
