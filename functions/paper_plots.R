## Shared helpers for the revision figure scripts in plots/ (dotplot, LFC scatter, gene lists, object cache).
suppressMessages({library(anndata); library(tidyverse); library(ggrepel)})

## keep the most recently read h5ad in memory so consecutive panels on the same object read it once
## (only one object is held at a time; the HTA objects are large)
.h5ad_cache <- new.env()
load_once <- function(path, ...){
  if (is.null(.h5ad_cache[[path]])){ rm(list=ls(.h5ad_cache), envir=.h5ad_cache); invisible(gc()); .h5ad_cache[[path]] <- read_h5ad(path, ...) }
  .h5ad_cache[[path]]
}
to_png <- function(pdf, r=140) system(paste0("pdftoppm -png -r ", r, " -singlefile '", pdf, "' '", sub("\\.pdf$", "", pdf), "'"))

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
  ax <- if(transpose)"gene" else group_var; ay <- if(transpose) group_var else "gene"
  if (zscore){ dot <- dot %>% group_by(gene) %>% mutate(avg=as.numeric(scale(avg))) %>% ungroup(); dot$avg[is.na(dot$avg)]<-0; fs <- scale_fill_gradient2(low="#2166ac",mid="white",high="#b2182b",midpoint=0,name="z-score")
  } else if (scale01){ dot <- dot %>% group_by(gene) %>% mutate(avg=(avg-min(avg))/(max(avg)-min(avg)+1e-9)) %>% ungroup(); fs <- scale_fill_gradient2(low=palette[1],mid=palette[2],high=palette[3],midpoint=0.5,limits=c(0,1),name="scaled expr")
  } else { mx<-max(dot$avg); fs <- scale_fill_gradient2(low=palette[1],mid=palette[2],high=palette[3],midpoint=mx/2,limits=c(0,mx)) }
  p <- ggplot(dot, aes(.data[[ax]], .data[[ay]])) + geom_point(aes(size=pct, fill=avg), shape=21, color="black", stroke=0.4) + fs +
    theme_classic() + theme(axis.text.x=element_text(angle=45,hjust=1)) + noital
  ggsave(save_name, p, width=width, height=height, dpi=800)
  system(paste0("pdftoppm -png -r 140 -singlefile '",sub("\\.pdf$","",save_name),".pdf' '",sub("\\.pdf$","",save_name),"'"))
}

## Gene-row order used by the candidate dotplots: score = mean + SD of the per-group mean expression across the
## panel's columns, ascending (lowly / evenly expressed genes end up at the top after rev()).
order_genes <- function(adata, genes, group_col, groups=NULL){
  g <- as.character(adata$obs[[group_col]])
  df <- as.data.frame(as.matrix(adata$X[, genes])) %>% mutate(.g=g)
  if (!is.null(groups)) df <- df %>% filter(.g %in% groups)
  df %>% pivot_longer(all_of(genes), names_to="gene", values_to="e") %>% group_by(gene,.g) %>% summarise(a=mean(e), .groups="drop") %>%
    group_by(gene) %>% summarise(sc=mean(a)+ifelse(is.na(sd(a)),0,sd(a)), .groups="drop") %>% arrange(sc) %>% pull(gene)
}

## ATC candidates (dediff4 DE, surface-coding) and the PTC candidates read from the PTC dediff4 DE table.
HITS_ATC <- c("TMEM158","IL13RA2","CD68","GJB2","MMP14","EREG","LY6E","CD70","TPBG","CD163L1","FZD1")
ptc_hits <- function(de_dir="data/revisions/dediff4_vs_HTA_v5"){
  dep <- read.csv(file.path(de_dir,"PTC_vs_HTA_final_results.csv"))
  surfp <- dep$surface_coding %in% c(TRUE,"True","TRUE","true")
  dep$gene[dep$percent_non_zero_cells>20 & dep$log2FoldChange>2 & !is.na(dep$padj) & dep$padj<0.1 & surfp]
}
IMM <- c("PTPRC","CD3D","NCAM1","FCGR3A","MS4A1","JCHAIN","CD14","LYZ","CLEC10A","FCER1A","MPO","TPSAB1","GYPA","CD34")
REFS_HK <- c("B2M","ACTB","GAPDH")
TISSUE_GROUPS <- c("Liver","Kidney","Pancreas","Heart","Brain","Adrenal_gland","Thyroid_gland","Skin","Esophagus","Trachea","Lung","Tongue","Eye","Serous_membranes","Mammary","Salivary_gland","Stomach","Small_intestine","Large_intestine","Gallbladder","Bladder","Ureter","Uterus","Fallopian_tube","Prostate","Muscle","Fat","Vasculature","Bone_marrow","Spleen","Lymph_node","Thymus","Blood")
IMM_GROUPS <- c("T cells","NK cells","B cells","Plasma cells","Monocytes_Macrophages","Dendritic cells","Neutrophils","Mast cells","Erythroid cells","Stem and Progenitor cells","Others")
DEDIFF4 <- c("Mesenchymal_dediff","ISG_high","Mesenchymal_dediff_cycling","Squamous_transdiff")

## LFC scatter for the dedifferentiated-subsets vs HTA DE (Fig. 2A ATC, Supp. Fig. 3A PTC).
lfc_scatter_dediff4 <- function(cc, save_pdf, height, de_dir="data/revisions/dediff4_vs_HTA_v5"){
  df <- read.csv(file.path(de_dir, paste0(cc,"_vs_HTA_final_results.csv")))
  sig <- df$percent_non_zero_cells>20 & df$log2FoldChange>2 & !is.na(df$padj) & df$padj<0.1
  surf <- sig & (df$surface_coding %in% c(TRUE,"True","TRUE","true"))
  df$highlight <- "grey"; df$highlight[sig] <- "#f15a29"; df$highlight[surf] <- "#8dc63f"
  df$label <- ifelse(surf, df$gene, NA)
  if (cc=="ATC") df$label <- ifelse(df$gene=="ICAM1", "ICAM1", df$label)   # ICAM1: manual label, ATC only
  p <- ggplot(df, aes(percent_non_zero_cells, log2FoldChange)) +
    geom_point(aes(color=highlight)) + scale_color_identity() +
    geom_hline(yintercept=c(0,2), linetype="dashed") + geom_vline(xintercept=20, linetype="dashed") +
    geom_label_repel(aes(label=label), max.overlaps=Inf, force=20, size=2.6) +
    theme_classic() + xlab("% dedifferentiated cells expressing") +
    ylab(paste0("log2 Fold Change (",cc," vs healthy)")) + ggtitle(paste0(cc,": surface targets")) + noital
  ggsave(save_pdf, p, width=4.5, height=height, dpi=600, bg="transparent"); to_png(save_pdf)
  cat("[", cc, "] sig=", sum(sig), " surf=", sum(surf), "\n")
}

## Candidate dotplots across patients / HTA non-immune / HTA immune + GTEx blood (Supp. Figs. 3 and 4).
per_patient_dotplot <- function(cc, hits, save_pdf, width, height, v5="data/revisions/epithelial_scsn_scvi_v5"){
  data <- load_once(file.path(v5,"epithelial_scsn_annotated2.h5ad")); annot <- as.character(data$obs$epi_v5_annot)
  sub <- data[data$obs$condition==cc & annot %in% DEDIFF4, ]
  scnt <- table(as.character(sub$obs$sample)); keep <- names(scnt)[scnt>=20]; sub <- sub[as.character(sub$obs$sample) %in% keep, ]
  tg <- hits[hits %in% sub$var_names]; ord <- order_genes(sub, tg, "sample")
  cat("[", cc, "] patients:", length(keep), " order(low->high):", paste(ord, collapse=", "), "\n")
  dotplot_bb(sub, ord, "sample", sort(keep), save_pdf, width=width, height=height, gene_levels=rev(ord), scale01=TRUE)
}
hta_dotplot <- function(hits, save_pdf, width, height, hta="data/HTA_build"){
  ha <- load_once(file.path(hta,"healthy_atlas.h5ad")); lv <- TISSUE_GROUPS[TISSUE_GROUPS %in% unique(as.character(ha$obs$broad_categories))]
  tg <- hits[hits %in% ha$var_names]; ord <- order_genes(ha, tg, "broad_categories", lv)
  g <- c(ord, REFS_HK[REFS_HK %in% ha$var_names])
  cat("order(low->high):", paste(ord, collapse=", "), "\n")
  dotplot_bb(ha, g, "broad_categories", lv, save_pdf, width=width, height=height, gene_levels=rev(g))
}
immune_blood_dotplot <- function(hits, save_prefix, width, height, hta="data/HTA_build"){
  hi <- load_once(file.path(hta,"healthy_immune_atlas.h5ad"))
  imm_lv <- IMM_GROUPS[IMM_GROUPS %in% unique(as.character(hi$obs$broad_categories))]
  tg <- hits[hits %in% hi$var_names]; ord <- order_genes(hi, tg, "broad_categories", imm_lv)
  g <- c(ord, IMM[IMM %in% hi$var_names])
  cat("order(low->high):", paste(ord, collapse=", "), "\n")
  dotplot_bb(hi, g, "broad_categories", imm_lv, paste0(save_prefix,"_HTA_immune.pdf"), width=width, height=height, gene_levels=rev(g))
  blood <- load_once(file.path(hta,"healthy_bulk_blood.h5ad"))           # GTEx whole blood: same gene order, rows line up
  g <- c(ord, IMM); g <- g[g %in% blood$var_names]
  dotplot_bb(blood, g, "dataset", "GTEx_Whole_Blood_bulkRNASeq", paste0(save_prefix,"_GTEx_blood.pdf"), width=2.8, height=height, gene_levels=rev(g))
}

## run the panels named on the command line (default: all)
run_panels <- function(PANELS){
  args <- toupper(commandArgs(trailingOnly=TRUE)); if (length(args)==0) args <- names(PANELS)
  bad <- setdiff(args, names(PANELS)); if (length(bad)) stop("unknown panel(s): ", paste(bad, collapse=", "), "; choose from ", paste(names(PANELS), collapse=", "))
  for (k in args){ cat("== panel", k, "\n"); PANELS[[k]]() }
}
