# FULL revision pass (all edits). Regenerates every affected panel + converts to PNG on the compute node.
suppressMessages({library(anndata); library(tidyverse); library(ggrastr); library(ggrepel)})

REV <- "data/revisions"
V5  <- file.path(REV, "epithelial_scsn_scvi_v5"); HTA <- "data/HTA_build"
FIG <- file.path(V5, "figures", "paper"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

clust_lv  <- c("Thyrocytes","Mesenchymal_dediff","ISG_high","Squamous_transdiff","Mesenchymal_dediff_cycling")
clust_col <- c(Thyrocytes="#f05006", Mesenchymal_dediff="#fca00c", ISG_high="#ce763b",
               Squamous_transdiff="#40916c", Mesenchymal_dediff_cycling="#473335")
cond_lv <- c("healthy","PTC","ATC")
src_lv  <- c("PW_NC_Progression","HL_SA_Dediff","RM_internal","LL_JCI_Transformation","YT_Fr_Ecosystems")
src_col <- setNames(c("#b23a48","#62b6cb","#f36e98","#78b177","#9862a2"), src_lv)
DIVlow <- "#053061"; DIVhigh <- "#67001f"
# names for the merged clustM (2c/2d)
cm_map <- c("5"="IL13RA2+ cluster 1","4"="IL13RA2+ cluster 2","2"="Dedifferentiated",
            "1"="matrix-secretory/quiescent","0"="Epithelial retained")
cm_order <- c("IL13RA2+ cluster 1","IL13RA2+ cluster 2","Dedifferentiated","matrix-secretory/quiescent","Epithelial retained")

noital <- theme(text = element_text(face="plain"), axis.text = element_text(face="plain"),
                axis.title = element_text(face="plain"), legend.text = element_text(face="plain"),
                legend.title = element_text(face="plain"), plot.title = element_text(face="plain"),
                strip.text = element_text(face="plain"))

# black-bordered dotplot. y_levels sets the y-axis order (top = LAST element).
dotplot_bb <- function(data, genes, group_var, group_var_levels, save_name, width, height,
                       transpose = FALSE, palette = c("#ffffff","#febd68","#9d0208"), min_expr = 0,
                       gene_levels = NULL) {
  genes <- genes[genes %in% data$var_names]
  expr <- as.data.frame(as.matrix(data$X[, genes])); expr$cell_id <- rownames(expr)
  meta <- data$obs; meta$cell_id <- rownames(meta)
  long <- expr %>% pivot_longer(all_of(genes), names_to = "gene", values_to = "expr") %>%
    left_join(meta[, c("cell_id", group_var)], by = "cell_id")
  dot <- long %>% group_by(gene, .data[[group_var]]) %>%
    summarise(pct = mean(expr > min_expr) * 100, avg = mean(expr), .groups = "drop") %>%
    mutate(avg = ifelse(is.na(avg), 0, avg))   # avg = mean over ALL cells (not just expressing)
  gl <- if (is.null(gene_levels)) genes else gene_levels
  dot$gene <- factor(dot$gene, levels = gl)
  dot[[group_var]] <- factor(as.character(dot[[group_var]]), levels = group_var_levels)
  mx <- max(dot$avg)
  ax <- if (transpose) "gene" else group_var; ay <- if (transpose) group_var else "gene"
  p <- ggplot(dot, aes(.data[[ax]], .data[[ay]])) +
    geom_point(aes(size = pct, fill = avg), shape = 21, color = "black", stroke = 0.4) +
    scale_fill_gradient2(low = palette[1], mid = palette[2], high = palette[3], midpoint = mx/2, limits = c(0, mx)) +
    theme_classic() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + noital
  ggsave(save_name, p, width = width, height = height, dpi = 800)
}

data <- read_h5ad(file.path(V5, "epithelial_scsn_annotated2.h5ad"))
tds  <- read.csv(file.path(V5, "figures", "TDS_singlecell_percell.csv"), row.names = 1)
data$obs$TDS_sc <- tds[rownames(data$obs), "TDS_sc"]
data$obs$epi_v5_annot <- factor(as.character(data$obs$epi_v5_annot), levels = clust_lv)
m <- data$obs; m$UMAP1 <- data$obsm$X_umap[,1]; m$UMAP2 <- data$obsm$X_umap[,2]
m$condition <- factor(as.character(m$condition), levels = cond_lv); m$source <- factor(as.character(m$source), levels = src_lv)

# Fig1A UMAP
p <- ggplot(m, aes(UMAP1, UMAP2, color = epi_v5_annot)) + scale_color_manual(values = clust_col, name="cluster") +
  rasterise(geom_point(size=0.1, alpha=0.8, shape=16), dpi=600) +
  theme_classic(base_size=20) + theme(axis.text=element_blank(), axis.ticks=element_blank()) + noital
ggsave(file.path(FIG,"Fig1A_epi_v5_UMAP_cluster.pdf"), p, width=10, height=7, dpi=600, bg="transparent")

# Fig1B composition (new colors)
p <- ggplot(m, aes(condition, fill=epi_v5_annot)) + geom_bar(position="fill") +
  scale_fill_manual(values=clust_col, name="cluster") + coord_flip() + scale_x_discrete(limits=rev(cond_lv)) +
  theme_classic(base_size=14) + ylab("% of condition's cells") + xlab("") + noital
ggsave(file.path(FIG,"Fig1B_condition_cluster_composition.pdf"), p, width=7, height=3)

# Fig1C markers: flipped, black borders, clusters on y with Thyrocytes at TOP (reverse y)
mk <- c("EPCAM","CDH1","KRT8","KRT9","KRT19","FN1","TG","TSHR","PAX8","TPO","S100A2","KRT17","ISG15","IFI27","TOP2A","MKI67")
dotplot_bb(data, mk, "epi_v5_annot", rev(clust_lv), file.path(FIG,"Fig1C_marker_dotplot.pdf"),
           width=8, height=4, transpose=TRUE, gene_levels=mk)

# Fig1D TDS per cluster (x = clusters, Thy left; darker-blue diverging; black border)
tdsm <- m %>% group_by(epi_v5_annot) %>% summarise(TDS=mean(TDS_sc), n=n())
tdsm$epi_v5_annot <- factor(as.character(tdsm$epi_v5_annot), levels=clust_lv)
p <- ggplot(tdsm, aes(epi_v5_annot,"TDS", size=n, fill=TDS)) + geom_point(shape=21, color="black", stroke=0.5) +
  scale_fill_gradient2(low=DIVlow, mid="white", high=DIVhigh, midpoint=0) + scale_size(range=c(6,16)) +
  theme_classic(base_size=13) + theme(axis.text.x=element_text(angle=45,hjust=1)) + xlab("") + ylab("") + noital
ggsave(file.path(FIG,"Fig1D_TDS_per_cluster_dotplot.pdf"), p, width=6, height=2.6)

# Supp2B per-sample composition (new colors)
samp_ord <- m %>% distinct(sample, condition) %>% arrange(match(condition, cond_lv), sample) %>% pull(sample)
m$sample <- factor(m$sample, levels=samp_ord)
p <- ggplot(m, aes(sample, fill=epi_v5_annot)) + geom_bar(position="fill") + scale_fill_manual(values=clust_col, name="cluster") +
  theme_classic(base_size=11) + ylab("Proportion") + xlab("sample") +
  theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5,size=6)) + noital
ggsave(file.path(FIG,"SuppFig2B_per_sample_cluster_composition.pdf"), p, width=14, height=4)

# Supp2C TDS aggregate: x=condition, y=cluster (Thy top), black border, darker-blue negative
agg <- m %>% group_by(condition, epi_v5_annot) %>% summarise(TDS=mean(TDS_sc), n=n(), .groups="drop") %>%
  group_by(condition) %>% mutate(pct=n/sum(n)*100) %>% ungroup()
agg$epi_v5_annot <- factor(as.character(agg$epi_v5_annot), levels=rev(clust_lv))
p <- ggplot(agg, aes(condition, epi_v5_annot, size=pct, fill=TDS)) + geom_point(shape=21, color="black", stroke=0.4) +
  scale_fill_gradient2(low=DIVlow, mid="white", high=DIVhigh, midpoint=0) + scale_size(range=c(1,14), name="% of condition") +
  scale_x_discrete(limits=cond_lv) + theme_classic(base_size=13) + xlab("") + ylab("") + noital
ggsave(file.path(FIG,"SuppFig2C_TDS_aggregate_dotplot.pdf"), p, width=5.5, height=3.4)

# Fig2A LFC dotplot (regenerated with noital)
df <- read.csv(file.path(REV,"mesench_vs_HTA_v5","ATC_vs_HTA_final_results.csv"))
istrue <- function(x) x %in% c(TRUE,"True","TRUE","true")
sig <- df$percent_non_zero_cells>20 & df$log2FoldChange>2 & !is.na(df$padj) & df$padj<0.1
df$highlight <- "grey"; df$highlight[sig] <- "#f15a29"; df$highlight[sig & istrue(df$surface_coding)] <- "#8dc63f"
df$label <- ifelse(sig & istrue(df$surface_coding), df$gene, NA); df$label <- ifelse(df$gene=="ICAM1","ICAM1",df$label)
p <- ggplot(df, aes(percent_non_zero_cells, log2FoldChange)) + geom_point(aes(color=highlight)) + scale_color_identity() +
  geom_hline(yintercept=c(0,2), linetype="dashed") + geom_vline(xintercept=20, linetype="dashed") +
  geom_label_repel(aes(label=label), max.overlaps=Inf, force=20) + theme_classic() +
  xlab("% Malignant / EMT cells expressing") + ylab("log2 Fold Change (ATC vs healthy)") + noital
ggsave(file.path(FIG,"Fig2A_ATC_LFC_dotplot.pdf"), p, width=4, height=7, dpi=600, bg="transparent")

# Fig2B ATC per-patient (IL13RA2 at top)
hits <- c("IL13RA2","CD70","TMEM158","PTPRR","MMP14","EREG","TPBG","FZD1","EMP3","CD68")
atc <- data[data$obs$condition=="ATC" & as.character(data$obs$epi_v5_annot)=="Mesenchymal_dediff", ]
dotplot_bb(atc, hits, "sample", sort(unique(as.character(atc$obs$sample))),
           file.path(FIG,"Fig2B_ATC_per_patient_dotplot.pdf"), width=5, height=3.5, gene_levels=rev(hits))

# Fig2C healthy tissue atlas
tissue_groups <- c("Liver","Kidney","Pancreas","Heart","Brain","Adrenal_gland","Thyroid_gland","Skin","Esophagus",
  "Trachea","Lung","Tongue","Eye","Serous_membranes","Mammary","Salivary_gland","Stomach","Small_intestine",
  "Large_intestine","Gallbladder","Bladder","Ureter","Uterus","Fallopian_tube","Prostate","Muscle","Fat",
  "Vasculature","Bone_marrow","Spleen","Lymph_node","Thymus","Blood")
ha <- read_h5ad(file.path(HTA,"healthy_atlas.h5ad"))
lv <- tissue_groups[tissue_groups %in% unique(as.character(ha$obs$broad_categories))]
g2c <- c(hits,"B2M","ACTB","GAPDH")
dotplot_bb(ha, g2c, "broad_categories", lv, file.path(FIG,"Fig2C_healthy_atlas_dotplot.pdf"),
           width=11, height=4, gene_levels=rev(g2c))

# Fig2D healthy immune atlas
hi <- read_h5ad(file.path(HTA,"healthy_immune_atlas.h5ad"))
imm_lv <- c("T cells","NK cells","B cells","Plasma cells","Monocytes_Macrophages","Dendritic cells",
            "Neutrophils","Mast cells","Erythroid cells","Stem and Progenitor cells","Others")
imm_lv <- imm_lv[imm_lv %in% unique(as.character(hi$obs$broad_categories))]
g2d <- c(hits,"PTPRC","CD3D","NCAM1","FCGR3A","MS4A1","JCHAIN","CD14","LYZ","CLEC10A","FCER1A","MPO","TPSAB1","GYPA","CD34")
dotplot_bb(hi, g2d, "broad_categories", imm_lv, file.path(FIG,"Fig2D_healthy_immune_dotplot.pdf"),
           width=4.5, height=6, gene_levels=rev(g2d))

# Fig2C-new ordered atc_epi: flipped, black borders, named clusters (IL13RA2+ cluster 1 at TOP)
re <- read_h5ad(file.path(V5,"atc_mesench_reembed.h5ad"))
re$obs$clustM_name <- cm_map[as.character(re$obs$clustM)]
gord <- c("IL13RA2","CD70","TMEM158","EREG","EPCAM","CDH1","VIM","TPO","TSHR","TG","FN1","CDH2",
          "IGFBP5","IGFBP7","NUPR1","AGR2","KRT8","KRT18","KRT19")
dotplot_bb(re, gord, "clustM_name", rev(cm_order), file.path(FIG,"Fig2Cnew_atc_epi_ordered_dotplot.pdf"),
           width=8.5, height=4, transpose=TRUE, gene_levels=gord)

# convert all to PNG (compute node)
pdfs <- Sys.glob(file.path(FIG,"Fig1*.pdf")); pdfs <- c(pdfs, Sys.glob(file.path(FIG,"SuppFig2*.pdf")), Sys.glob(file.path(FIG,"Fig2*.pdf")))
for (f in pdfs) system(paste0("pdftoppm -png -r 130 -singlefile '", f, "' '", sub("\\.pdf$","",f), "'"))
cat("[DONE] revised R panels + PNGs ->", FIG, "\n")
