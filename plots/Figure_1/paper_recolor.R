suppressMessages({library(anndata); library(tidyverse); library(ggrastr)})
V5 <- "data/revisions/epithelial_scsn_scvi_v5"
FIG <- file.path(V5,"figures","paper")
clust_lv  <- c("Thyrocytes","Mesenchymal_dediff","ISG_high","Squamous_transdiff","Mesenchymal_dediff_cycling")
clust_col <- c(Thyrocytes="#f05006", Mesenchymal_dediff="#fca00c", ISG_high="#ce763b",
               Squamous_transdiff="#40916c", Mesenchymal_dediff_cycling="#473335")
cond_lv <- c("healthy","PTC","ATC")
noital <- theme(text=element_text(face="plain"), axis.title=element_text(face="plain"),
                legend.text=element_text(face="plain"), legend.title=element_text(face="plain"),
                plot.title=element_text(face="plain"))
blank_ax <- theme(axis.text=element_blank(), axis.ticks=element_blank())
data <- read_h5ad(file.path(V5,"epithelial_scsn_annotated2.h5ad"))
m <- data$obs; m$UMAP1 <- data$obsm$X_umap[,1]; m$UMAP2 <- data$obsm$X_umap[,2]
m$epi_v5_annot <- factor(as.character(m$epi_v5_annot), levels=clust_lv)
m$condition <- factor(as.character(m$condition), levels=cond_lv)
# Fig1A UMAP (axis blank fixed)
p <- ggplot(m, aes(UMAP1,UMAP2,color=epi_v5_annot)) + scale_color_manual(values=clust_col, name="cluster") +
  rasterise(geom_point(size=0.1,alpha=0.8,shape=16), dpi=600) + theme_classic(base_size=20) + noital + blank_ax
ggsave(file.path(FIG,"Fig1A_epi_v5_UMAP_cluster.pdf"), p, width=10, height=7, dpi=600, bg="transparent")
# Fig1B
p <- ggplot(m, aes(condition, fill=epi_v5_annot)) + geom_bar(position="fill") +
  scale_fill_manual(values=clust_col, name="cluster") + coord_flip() + scale_x_discrete(limits=rev(cond_lv)) +
  theme_classic(base_size=14) + ylab("% of condition's cells") + xlab("") + noital
ggsave(file.path(FIG,"Fig1B_condition_cluster_composition.pdf"), p, width=7, height=3)
# Supp2B
samp_ord <- m %>% distinct(sample,condition) %>% arrange(match(condition,cond_lv),sample) %>% pull(sample)
m$sample <- factor(m$sample, levels=samp_ord)
p <- ggplot(m, aes(sample, fill=epi_v5_annot)) + geom_bar(position="fill") + scale_fill_manual(values=clust_col, name="cluster") +
  theme_classic(base_size=11) + ylab("Proportion") + xlab("sample") + theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5,size=6)) + noital
ggsave(file.path(FIG,"SuppFig2B_per_sample_cluster_composition.pdf"), p, width=14, height=4)
for (f in c("Fig1A_epi_v5_UMAP_cluster","Fig1B_condition_cluster_composition","SuppFig2B_per_sample_cluster_composition"))
  system(paste0("pdftoppm -png -r 130 -singlefile '",file.path(FIG,f),".pdf' '",file.path(FIG,f),"'"))
cat("[DONE] recolored Fig1A/1B/Supp2B\n")
