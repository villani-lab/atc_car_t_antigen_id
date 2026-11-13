suppressMessages({library(anndata); library(tidyverse)})
V5 <- "data/revisions/epithelial_scsn_scvi_v5"; FIG <- file.path(V5,"figures","paper")
clust_lv <- c("Thyrocytes","Mesenchymal_dediff","ISG_high","Squamous_transdiff","Mesenchymal_dediff_cycling")
noital <- theme(text=element_text(face="plain"), axis.text=element_text(face="plain"), axis.title=element_text(face="plain"),
                legend.text=element_text(face="plain"), legend.title=element_text(face="plain"), plot.title=element_text(face="plain"))
dotplot_bb <- function(data, genes, group_var, group_var_levels, save_name, width, height,
                       transpose=FALSE, palette=c("#ffffff","#febd68","#9d0208"), min_expr=0, gene_levels=NULL, zscore=FALSE, scale01=FALSE){
  genes <- genes[genes %in% data$var_names]
  expr <- as.data.frame(as.matrix(data$X[, genes])); expr$cell_id <- rownames(expr); meta <- data$obs; meta$cell_id <- rownames(meta)
  long <- expr %>% pivot_longer(all_of(genes), names_to="gene", values_to="expr") %>% left_join(meta[,c("cell_id",group_var)], by="cell_id")
  dot <- long %>% group_by(gene, .data[[group_var]]) %>% summarise(pct=mean(expr>min_expr)*100, avg=mean(expr), .groups="drop") %>% mutate(avg=ifelse(is.na(avg),0,avg))
  gl <- if(is.null(gene_levels)) genes else gene_levels
  dot$gene <- factor(dot$gene, levels=gl); dot[[group_var]] <- factor(as.character(dot[[group_var]]), levels=group_var_levels)
  if (zscore){ dot <- dot %>% group_by(gene) %>% mutate(avg=as.numeric(scale(avg))) %>% ungroup(); dot$avg[is.na(dot$avg)]<-0
    fs <- scale_fill_gradient2(low="#2166ac",mid="white",high="#b2182b",midpoint=0,name="z-score")
  } else if (scale01){ dot <- dot %>% group_by(gene) %>% mutate(avg=(avg-min(avg))/(max(avg)-min(avg)+1e-9)) %>% ungroup()
    fs <- scale_fill_gradient2(low=palette[1],mid=palette[2],high=palette[3],midpoint=0.5,limits=c(0,1),name="scaled expr")
  } else { mx<-max(dot$avg); fs <- scale_fill_gradient2(low=palette[1],mid=palette[2],high=palette[3],midpoint=mx/2,limits=c(0,mx)) }
  ax <- if(transpose)"gene" else group_var; ay <- if(transpose) group_var else "gene"
  p <- ggplot(dot, aes(.data[[ax]], .data[[ay]])) + geom_point(aes(size=pct, fill=avg), shape=21, color="black", stroke=0.4) + fs +
    theme_classic() + theme(axis.text.x=element_text(angle=45,hjust=1)) + noital
  ggsave(save_name, p, width=width, height=height, dpi=800)
}
data <- read_h5ad(file.path(V5,"epithelial_scsn_annotated2.h5ad")); data$obs$epi_v5_annot <- factor(as.character(data$obs$epi_v5_annot), levels=clust_lv)
# Fig1C: scale-to-1, compress Y
mk <- c("EPCAM","CDH1","TG","TSHR","PAX8","TPO","FN1","KRT8","KRT18","KRT19","ISG15","IFI27","S100A2","KRT17","TOP2A","MKI67")
dotplot_bb(data, mk, "epi_v5_annot", rev(clust_lv), file.path(FIG,"Fig1C_marker_dotplot.pdf"), width=8, height=3, transpose=TRUE, gene_levels=mk, scale01=TRUE)
# Fig2B: ATC (Mesench_dediff + ISG_high + cycling), patients filtered >=20 cells across all three, scale-to-1
hits <- c("IL13RA2","CD70","TMEM158","GJB2","FZD1","MMP14","EREG","TPBG","CD68","CD163L1")
clusters3 <- c("Mesenchymal_dediff","ISG_high","Mesenchymal_dediff_cycling")
mask <- data$obs$condition=="ATC" & as.character(data$obs$epi_v5_annot) %in% clusters3; atc <- data[mask, ]
scnt <- table(as.character(atc$obs$sample)); keep <- names(scnt)[scnt>=20]; atc <- atc[as.character(atc$obs$sample) %in% keep, ]
cat("[Fig2B] clusters:", paste(clusters3,collapse="+"), " patients kept:", length(keep), "\n")
dotplot_bb(atc, hits, "sample", sort(keep), file.path(FIG,"Fig2B_ATC_per_patient_dotplot.pdf"), width=4, height=3.5, gene_levels=rev(hits), scale01=TRUE)
for (f in c("Fig1C_marker_dotplot","Fig2B_ATC_per_patient_dotplot")) system(paste0("pdftoppm -png -r 140 -singlefile '",file.path(FIG,f),".pdf' '",file.path(FIG,f),"'"))
cat("[DONE] 1C+2B scale01\n")
