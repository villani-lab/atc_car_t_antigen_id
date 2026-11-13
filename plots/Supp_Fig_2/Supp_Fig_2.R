## Supplementary Figure 2, R panels (S2A-S2G, S2I colour bar). Run from the repository root:
##   Rscript plots/Supp_Fig_2/Supp_Fig_2.R           # all panels
##   Rscript plots/Supp_Fig_2/Supp_Fig_2.R S2F       # selected panels
## Writes figures/Supp_Fig_2/. Python panel (S2H): Supp_Fig_2.py.
## S2I heatmap: analysis/infercnv/infercnv_replot_hcl.R (writes the heatmap and the dendrogram this colour bar follows).
source("functions/R_functions.R")   # libraries, data_folder
source("functions/paper_plots.R")   # load_once, to_png, run_panels
suppressMessages(library(ape))
FIG <- "figures/Supp_Fig_2"; dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
ALL <- paste0(data_folder, "thyroid_cancer_all_cells.h5ad")
V5  <- "data/revisions/epithelial_scsn_scvi_v5"
EPI <- file.path(V5, "epithelial_scsn_annotated2.h5ad")

dataset_lv  <- c('PW_NC_Progression', 'HL_SA_Dediff', 'RM_internal', 'LL_JCI_Transformation', 'YT_Fr_Ecosystems')
dataset_col <- c("#b23a48", "#62b6cb", "#f36e98", "#78b177", "#9862a2")
lineage_col <- c('#ffb703', "#9dd076", "#c65ccd", '#c1121f', '#3bceac', '#43a448', '#3bacf2', '#0a9396', '#bf6535', "#ff87ab")
clust_lv  <- c("Thyrocytes", "Mesenchymal_dediff", "ISG_high", "Squamous_transdiff", "Mesenchymal_dediff_cycling")
clust_col <- c(Thyrocytes = "#f05006", Mesenchymal_dediff = "#fca00c", ISG_high = "#ce763b",
               Squamous_transdiff = "#40916c", Mesenchymal_dediff_cycling = "#473335")
cond_lv <- c("healthy", "PTC", "ATC")
noital_ax <- theme(text = element_text(face = "plain"), axis.title = element_text(face = "plain"),
                   legend.text = element_text(face = "plain"), legend.title = element_text(face = "plain"),
                   plot.title = element_text(face = "plain"))

all_meta <- function(){
  data <- load_once(ALL); meta_data <- data$obs
  meta_data$UMAP1 <- data$obsm$X_umap[, 1]; meta_data$UMAP2 <- data$obsm$X_umap[, 2]
  meta_data$source <- factor(meta_data$source, levels = dataset_lv)
  meta_data %>% arrange(source)
}
epi_meta <- function(){
  data <- load_once(EPI)
  m <- data$obs; m$UMAP1 <- data$obsm$X_umap[, 1]; m$UMAP2 <- data$obsm$X_umap[, 2]
  m$epi_v5_annot <- factor(as.character(m$epi_v5_annot), levels = clust_lv)
  m$condition <- factor(as.character(m$condition), levels = cond_lv)
  m$source <- factor(as.character(m$source), levels = dataset_lv)
  m
}

## ---- S2A: all thyroid cells, coloured by study
figS2A <- function(){
  p <- ggplot(data = all_meta(), aes(x = UMAP1, y = UMAP2, color = source)) + scale_color_manual(values = dataset_col) +
    rasterize(geom_point(size = 0.0005, alpha = 0.6, shape = 16)) + theme_classic(base_size = 20) + theme(axis.text = element_blank())
  ggsave(file.path(FIG, "SuppFig2A_dataset_UMAP.pdf"), p, width = 15, height = 11, dpi = 1000, bg = "transparent")
}

## ---- S2B: study composition of each major lineage
figS2B <- function(){
  p <- ggplot(all_meta(), aes(x = cell_type, fill = source)) + scale_fill_manual(values = dataset_col) + geom_bar(position = "fill") +
    theme_classic() + ylab("Proportion") + xlab("Disease") + ggtitle("Source Composition by Disease") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(FIG, "SuppFig2B_lineage_by_dataset.pdf"), p, width = 5, height = 5)
}

## ---- S2C: major-lineage composition of each donor
figS2C <- function(){
  p <- ggplot(all_meta(), aes(x = sample, fill = cell_type)) + scale_fill_manual(values = lineage_col) + geom_bar(position = "fill") +
    theme_classic() + ylab("Proportion") + xlab("Disease") + facet_grid(. ~ condition + sample, scales = "free_x") +
    ggtitle("Source Composition by Disease") + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(FIG, "SuppFig2C_donor_lineage_composition.pdf"), p, width = 15, height = 5)
}

## ---- S2D: epithelial cells, coloured by study
figS2D <- function(){
  p <- ggplot(epi_meta(), aes(UMAP1, UMAP2, color = source)) + scale_color_manual(values = setNames(dataset_col, dataset_lv), name = "source") +
    rasterise(geom_point(size = 0.1, alpha = 0.8, shape = 16), dpi = 600) +
    theme_classic(base_size = 20) + theme(axis.text = element_blank(), axis.ticks = element_blank())
  ggsave(file.path(FIG, "SuppFig2D_epithelial_dataset_UMAP.pdf"), p, width = 10, height = 7, dpi = 600, bg = "transparent")
}

## ---- S2E: epithelial subset composition of each donor
figS2E <- function(){
  m <- epi_meta()
  samp_ord <- m %>% distinct(sample, condition) %>% arrange(match(condition, cond_lv), sample) %>% pull(sample)
  m$sample <- factor(m$sample, levels = samp_ord)
  p <- ggplot(m, aes(sample, fill = epi_v5_annot)) + geom_bar(position = "fill") + scale_fill_manual(values = clust_col, name = "cluster") +
    theme_classic(base_size = 11) + ylab("Proportion") + xlab("sample") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 6)) + noital_ax
  f <- file.path(FIG, "SuppFig2E_donor_epithelial_composition.pdf")
  ggsave(f, p, width = 14, height = 4); to_png(f, 130)
}

## ---- S2F: ATC vs PTC within mesenchymal dedifferentiated cells (pseudobulk DESeq2: analysis/DE/mesench_ptc_atc_deseq2_v5.R)
figS2F <- function(){
  df <- read.csv(file.path(V5, "mesench_ptc_atc_deseq2", "ATC_vs_PTC_mesench_dediff_DESeq2.csv"))
  LFC <- 1; P <- 0.05
  df <- df %>% mutate(dir = case_when(padj < P & log2FoldChange >  LFC ~ "up in ATC",
                                      padj < P & log2FoldChange < -LFC ~ "up in PTC", TRUE ~ "ns"))
  CUR <- c("TSHR","TG","PAX8","TPO","FOXE1","DIO2", "TGFB1","ZEB1","TWIST1","SNAI2","VIM","FN1","MMP14","POSTN","SPARC","COL1A1")
  junk <- "^LINC|^A[CLP][0-9]{5}|\\.[0-9]+$|^MIR[0-9]|^SNOR|^Z[0-9]{5}|orf"
  cand <- df %>% filter(!grepl(junk, gene))
  top10 <- bind_rows(cand %>% filter(dir == "up in ATC") %>% arrange(padj) %>% head(10),
                     cand %>% filter(dir == "up in PTC") %>% arrange(padj) %>% head(10))
  cur <- cand %>% filter(gene %in% CUR, dir != "ns", !gene %in% top10$gene)
  TOPCOL <- "black"; CURCOL <- "#984ea3"
  cols <- c("up in ATC" = "#e41a1c", "up in PTC" = "#377eb8", "ns" = "grey80")
  xbreaks <- c(-20, -10, -5, -2, -1, 0, 1, 2, 5, 10, 20)
  p <- ggplot(df, aes(log2FoldChange, -log10(padj))) +
    geom_point(aes(color = dir), size = 1.2, alpha = 0.7) + scale_color_manual(values = cols, name = NULL) +
    geom_vline(xintercept = c(-LFC, LFC), lty = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(P), lty = "dashed", color = "grey40") +
    geom_point(data = top10, shape = 21, fill = NA, color = TOPCOL, size = 2.4, stroke = 0.5) +
    geom_point(data = cur,   shape = 21, fill = NA, color = CURCOL, size = 2.4, stroke = 0.8) +
    geom_label_repel(data = top10, aes(label = gene), color = TOPCOL, size = 3, max.overlaps = Inf, force = 25, seed = 1,
                     min.segment.length = 0, segment.color = TOPCOL, label.size = 0.25) +
    geom_label_repel(data = cur, aes(label = gene), color = CURCOL, fontface = "bold", size = 3, max.overlaps = Inf, force = 25, seed = 1,
                     min.segment.length = 0, segment.color = CURCOL, label.size = 0.25) +
    scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10), breaks = xbreaks) +
    labs(x = "log2 fold change (ATC / PTC)  [pseudo-log10 axis]", y = "-log10 adjusted p",
         title = "Mesenchymal_dediff ATC vs PTC (pseudobulk DESeq2)",
         subtitle = "labels: black = top-10 DE per side  ·  purple = canonical thyroid/EMT markers") +
    theme_classic(base_size = 13)
  f <- file.path(FIG, "SuppFig2F_ATC_vs_PTC_volcano.pdf")
  ggsave(f, p, width = 7.5, height = 6.2, dpi = 300); to_png(f)
}

## ---- S2G: mean TDS per epithelial subset and diagnosis (size = % of the diagnosis' cells in the subset)
figS2G <- function(){
  m <- read_h5ad(EPI, backed = "r")$obs                                      # obs only
  tds <- read.csv(file.path(V5, "figures", "TDS_singlecell_percell.csv"), row.names = 1)
  m$TDS_sc <- tds[rownames(m), "TDS_sc"]
  m$condition <- factor(as.character(m$condition), levels = cond_lv)
  agg <- m %>% group_by(condition, epi_v5_annot) %>% summarise(TDS = mean(TDS_sc), n = n(), .groups = "drop") %>%
    group_by(condition) %>% mutate(pct = n / sum(n) * 100) %>% ungroup()
  agg$epi_v5_annot <- factor(as.character(agg$epi_v5_annot), levels = clust_lv)
  rng <- range(agg$TDS)
  p <- ggplot(agg, aes(x = epi_v5_annot, y = condition, size = pct, fill = TDS)) +
    geom_point(shape = 21, color = "black", stroke = 0.5) +
    scale_fill_gradientn(colours = c("#053061", "white", "#b2182b"), values = scales::rescale(c(rng[1], 0, rng[2])), limits = rng, name = "mean TDS") +
    scale_size(range = c(1, 14), name = "% of condition") + scale_y_discrete(limits = rev(cond_lv)) +
    theme_classic(base_size = 13) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + xlab("") + ylab("")
  f <- file.path(FIG, "SuppFig2G_TDS_dotplot.pdf")
  ggsave(f, p, width = 7, height = 3.2); to_png(f)
}

## ---- S2I (colour bar): epithelial subset of each ATC cell, in inferCNV dendrogram order
figS2I <- function(){
  tree <- read.tree("data/infercnv_v5/run_hcl/infercnv.observations_dendrogram.txt")
  tip_order <- tree$tip.label
  meta_data <- read.csv("data/epi_v5_obs_annot.csv", row.names = 1)               # obs_name, epi_v5_annot
  lv  <- c(clust_lv, "Excluded"); col <- c(clust_col, Excluded = "#d9d9d9")
  cell_bar <- data.frame(label = tip_order, stringsAsFactors = FALSE)
  cell_bar$cell_type <- meta_data[cell_bar$label, "epi_v5_annot"]
  cell_bar$cell_type[is.na(cell_bar$cell_type)] <- "Excluded"
  cat("cells:", length(tip_order), " matched:", sum(cell_bar$cell_type != "Excluded"), "\n")
  cell_bar$cell_type <- factor(cell_bar$cell_type, levels = lv)
  cell_bar$label <- factor(cell_bar$label, levels = rev(tip_order))
  p <- ggplot(cell_bar, aes(y = label, x = 1, fill = cell_type)) + geom_tile() + scale_y_discrete(limits = rev(tip_order)) +
    scale_fill_manual(values = col, name = "Cell Type", drop = FALSE) + theme_void() + theme(legend.position = "right")
  f <- file.path(FIG, "SuppFig2I_inferCNV_subset_bar.pdf")
  ggsave(f, p, width = 3, height = 10, dpi = 600, bg = "transparent"); to_png(f)
}

run_panels(list("S2A" = figS2A, "S2B" = figS2B, "S2C" = figS2C, "S2D" = figS2D, "S2E" = figS2E,
                "S2F" = figS2F, "S2G" = figS2G, "S2I" = figS2I))
