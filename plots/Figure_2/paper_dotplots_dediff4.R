## ALL Fig2 dotplots (ATC + PTC + GTEx whole-blood companions) through ONE plotting function: dotplot_bb.
## dotplot_bb is copied VERBATIM from paper_fig2cf.R (the fn that made figures/paper) -> zero differences
## in plotting between ATC and PTC. Only changes vs the originals: the dediff4 target gene list, and the
## gene-row order (low-expression-on-top). Cell selection / dims / scale01-vs-absolute / colors preserved.
## Usage: Rscript paper_dotplots_dediff4.R {epi|atlas|immune|scatter}   (one heavy object per process)
suppressMessages({library(anndata); library(tidyverse); library(ggrepel)})
panel <- commandArgs(trailingOnly=TRUE)[1]
REV <- "data/revisions"
V5  <- file.path(REV,"epithelial_scsn_scvi_v5"); HTA <- "data/HTA_build"
DE  <- file.path(REV,"dediff4_vs_HTA_v5"); FIG <- file.path(V5,"figures","paper_dediff4"); dir.create(FIG, showWarnings=FALSE, recursive=TRUE)
noital <- theme(text=element_text(face="plain"), axis.text=element_text(face="plain"), axis.title=element_text(face="plain"),
                legend.text=element_text(face="plain"), legend.title=element_text(face="plain"), plot.title=element_text(face="plain"))

## ---- dotplot_bb: VERBATIM from paper_fig2cf.R (do not modify) ----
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

## ---- gene sets ----
HITS_ATC <- c("TMEM158","IL13RA2","CD68","GJB2","MMP14","EREG","LY6E","CD70","TPBG","CD163L1","FZD1")   # dediff4 ATC surface
IMM <- c("PTPRC","CD3D","NCAM1","FCGR3A","MS4A1","JCHAIN","CD14","LYZ","CLEC10A","FCER1A","MPO","TPSAB1","GYPA","CD34")
REFS_HK <- c("B2M","ACTB","GAPDH")
dep <- read.csv(file.path(DE,"PTC_vs_HTA_final_results.csv"))                                             # dediff4 PTC surface set
surfp <- dep$surface_coding %in% c(TRUE,"True","TRUE","true")
sigp  <- dep$percent_non_zero_cells>20 & dep$log2FoldChange>2 & !is.na(dep$padj) & dep$padj<0.1 & surfp
HITS_PTC <- dep$gene[sigp]
cat("[PTC targets]", length(HITS_PTC), ":", paste(HITS_PTC, collapse=", "), "\n")

## Gene-row order is computed inline per panel: score = mean(per-group all-cell mean) + SD across the
## panel's columns, ASCENDING -> lowly/evenly expressed genes first (they land at the TOP after rev()).

if (panel=="scatter"){
  for (cc in c("ATC","PTC")){
    df <- read.csv(file.path(DE, paste0(cc,"_vs_HTA_final_results.csv")))
    sig <- df$percent_non_zero_cells>20 & df$log2FoldChange>2 & !is.na(df$padj) & df$padj<0.1
    surf <- sig & (df$surface_coding %in% c(TRUE,"True","TRUE","true"))
    df$highlight <- "grey"; df$highlight[sig] <- "#f15a29"; df$highlight[surf] <- "#8dc63f"
    df$label <- ifelse(surf, df$gene, NA)
    if (cc=="ATC") df$label <- ifelse(df$gene=="ICAM1", "ICAM1", df$label)   # ICAM1: manual hardcoded label, ATC only
    p <- ggplot(df, aes(percent_non_zero_cells, log2FoldChange)) +
      geom_point(aes(color=highlight)) + scale_color_identity() +
      geom_hline(yintercept=c(0,2), linetype="dashed") + geom_vline(xintercept=20, linetype="dashed") +
      geom_label_repel(aes(label=label), max.overlaps=Inf, force=20, size=2.6) +
      theme_classic() + xlab("% dedifferentiated cells expressing") +
      ylab(paste0("log2 Fold Change (",cc," vs healthy)")) + ggtitle(paste0("Fig 2A (",cc,"): surface targets")) + noital
    nm <- file.path(FIG, paste0("Fig2A_",cc,"_LFC_dotplot"))
    ggsave(paste0(nm,".pdf"), p, width=4.5, height=ifelse(cc=="ATC",7,8), dpi=600, bg="transparent")
    system(paste0("pdftoppm -png -r 140 -singlefile '",nm,".pdf' '",nm,"'"))
    cat("[2A",cc,"] sig=",sum(sig)," surf=",sum(surf),"\n")
  }

} else if (panel=="epi"){
  data <- read_h5ad(file.path(V5,"epithelial_scsn_annotated2.h5ad")); annot <- as.character(data$obs$epi_v5_annot)
  ## Fig2B per-patient. Cell scope = all 4 dediff clusters for BOTH ATC and PTC (unified). scale01.
  DEDIFF4 <- c("Mesenchymal_dediff","ISG_high","Mesenchymal_dediff_cycling","Squamous_transdiff")
  specs <- list(ATC=list(hits=HITS_ATC, cl=DEDIFF4, w=4,   h=3.5),
                PTC=list(hits=HITS_PTC, cl=DEDIFF4, w=6.5, h=7.5))
  for (cc in names(specs)){
    sp <- specs[[cc]]; m <- data$obs$condition==cc & annot %in% sp$cl; sub <- data[m, ]
    scnt <- table(as.character(sub$obs$sample)); keep <- names(scnt)[scnt>=20]; sub <- sub[as.character(sub$obs$sample) %in% keep, ]
    tg <- sp$hits[sp$hits %in% sub$var_names]
    ord <- as.data.frame(as.matrix(sub$X[, tg])) %>% mutate(.g=as.character(sub$obs$sample)) %>%
      pivot_longer(all_of(tg), names_to="gene", values_to="e") %>% group_by(gene,.g) %>% summarise(a=mean(e), .groups="drop") %>%
      group_by(gene) %>% summarise(sc=mean(a)+ifelse(is.na(sd(a)),0,sd(a)), .groups="drop") %>% arrange(sc) %>% pull(gene)
    cat("[2B",cc,"] patients:",length(keep)," order(low->high):",paste(ord,collapse=", "),"\n")
    dotplot_bb(sub, ord, "sample", sort(keep), file.path(FIG,paste0("Fig2B_",cc,"_per_patient_dotplot.pdf")),
               width=sp$w, height=sp$h, gene_levels=rev(ord), scale01=TRUE)
  }
  ## by-condition (ATC targets, Mesench_dediff, transpose). Order by ATC-group mean desc (shows ATC-specificity).
  mm <- annot=="Mesenchymal_dediff" & data$obs$condition %in% c("ATC","PTC"); md <- data[mm, ]
  tg <- HITS_ATC[HITS_ATC %in% md$var_names]
  ordbc <- as.data.frame(as.matrix(md$X[md$obs$condition=="ATC", tg])) %>% summarise(across(everything(), mean)) %>%
    pivot_longer(everything(), names_to="gene", values_to="a") %>% arrange(desc(a)) %>% pull(gene)
  cat("[by-condition] order:",paste(ordbc,collapse=", "),"\n")
  dotplot_bb(md, ordbc, "condition", c("ATC","PTC"), file.path(FIG,"Fig2_ATCtargets_by_condition_dotplot.pdf"),
             width=6, height=2.6, transpose=TRUE, gene_levels=ordbc)

} else if (panel=="atlas"){
  tissue_groups <- c("Liver","Kidney","Pancreas","Heart","Brain","Adrenal_gland","Thyroid_gland","Skin","Esophagus","Trachea","Lung","Tongue","Eye","Serous_membranes","Mammary","Salivary_gland","Stomach","Small_intestine","Large_intestine","Gallbladder","Bladder","Ureter","Uterus","Fallopian_tube","Prostate","Muscle","Fat","Vasculature","Bone_marrow","Spleen","Lymph_node","Thymus","Blood")
  ha <- read_h5ad(file.path(HTA,"healthy_atlas.h5ad")); lv <- tissue_groups[tissue_groups %in% unique(as.character(ha$obs$broad_categories))]
  for (cc in c("ATC","PTC")){
    tg0 <- if (cc=="ATC") HITS_ATC else HITS_PTC; tg <- tg0[tg0 %in% ha$var_names]
    ord <- as.data.frame(as.matrix(ha$X[, tg])) %>% mutate(.g=as.character(ha$obs$broad_categories)) %>% filter(.g %in% lv) %>%
      pivot_longer(all_of(tg), names_to="gene", values_to="e") %>% group_by(gene,.g) %>% summarise(a=mean(e), .groups="drop") %>%
      group_by(gene) %>% summarise(sc=mean(a)+ifelse(is.na(sd(a)),0,sd(a)), .groups="drop") %>% arrange(sc) %>% pull(gene)
    g <- c(ord, REFS_HK[REFS_HK %in% ha$var_names]); nm <- if (cc=="ATC") "Fig2C_healthy_atlas_dotplot.pdf" else "Fig2C_PTC_healthy_atlas_dotplot.pdf"
    cat("[2C",cc,"] order(low->high):",paste(ord,collapse=", "),"\n")
    dotplot_bb(ha, g, "broad_categories", lv, file.path(FIG,nm), width=if(cc=="ATC")9.5 else 10, height=if(cc=="ATC")4.5 else 8, gene_levels=rev(g))
  }

} else if (panel=="immune"){
  hi <- read_h5ad(file.path(HTA,"healthy_immune_atlas.h5ad"))
  imm_lv <- c("T cells","NK cells","B cells","Plasma cells","Monocytes_Macrophages","Dendritic cells","Neutrophils","Mast cells","Erythroid cells","Stem and Progenitor cells","Others")
  imm_lv <- imm_lv[imm_lv %in% unique(as.character(hi$obs$broad_categories))]
  ord2d <- list()
  for (cc in c("ATC","PTC")){
    tg0 <- if (cc=="ATC") HITS_ATC else HITS_PTC; tg <- tg0[tg0 %in% hi$var_names]
    ord <- as.data.frame(as.matrix(hi$X[, tg])) %>% mutate(.g=as.character(hi$obs$broad_categories)) %>% filter(.g %in% imm_lv) %>%
      pivot_longer(all_of(tg), names_to="gene", values_to="e") %>% group_by(gene,.g) %>% summarise(a=mean(e), .groups="drop") %>%
      group_by(gene) %>% summarise(sc=mean(a)+ifelse(is.na(sd(a)),0,sd(a)), .groups="drop") %>% arrange(sc) %>% pull(gene)
    ord2d[[cc]] <- ord; g <- c(ord, IMM[IMM %in% hi$var_names])
    nm <- if (cc=="ATC") "Fig2D_healthy_immune_dotplot.pdf" else "Fig2D_PTC_healthy_immune_dotplot.pdf"
    cat("[2D",cc,"] order(low->high):",paste(ord,collapse=", "),"\n")
    dotplot_bb(hi, g, "broad_categories", imm_lv, file.path(FIG,nm), width=if(cc=="ATC")4.5 else 5, height=if(cc=="ATC")6 else 9, gene_levels=rev(g))
  }
  rm(hi); gc()
  ## GTEx whole-blood companions: SAME gene order as the respective 2D panel (rows align beside it)
  blood <- read_h5ad(file.path(HTA,"healthy_bulk_blood.h5ad")); lvb <- "GTEx_Whole_Blood_bulkRNASeq"
  for (cc in c("ATC","PTC")){
    g <- c(ord2d[[cc]], IMM); g <- g[g %in% blood$var_names]
    nm <- if (cc=="ATC") "Fig2D_ATC_GTEx_whole_blood_companion.pdf" else "Fig2D_PTC_GTEx_whole_blood_companion.pdf"
    dotplot_bb(blood, g, "dataset", lvb, file.path(FIG,nm), width=2.8, height=if(cc=="ATC")6 else 9, gene_levels=rev(g))
  }

} else if (panel=="clusters"){
  ## ATC cells only, 4 dediff clusters (named labels) on y, 5 target genes on x. dotplot_bb (absolute, transpose).
  clust_lv <- c("Mesenchymal_dediff","ISG_high","Squamous_transdiff","Mesenchymal_dediff_cycling")
  g5 <- c("IL13RA2","TMEM158","FZD1","CD163L1","CD70")
  data <- read_h5ad(file.path(V5,"epithelial_scsn_annotated2.h5ad"))
  data <- data[data$obs$condition=="ATC" & as.character(data$obs$epi_v5_annot) %in% clust_lv, ]
  cat("[clusters] subset to ATC + 4 dediff clusters:", data$n_obs, "cells\n")
  dotplot_bb(data, g5, "epi_v5_annot", rev(clust_lv), file.path(FIG,"Fig2_epi_clusters_5targets_dotplot.pdf"),
             width=3.5, height=2.8, transpose=TRUE, gene_levels=g5)
}
cat("[DONE]", panel, "->", FIG, "\n")
