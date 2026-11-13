# DESeq2 ATC vs PTC within Mesenchymal_dediff (epi_v5) pseudobulk (input: mesench_ptc_atc_pseudobulk_v5.py).
# +log2FC = up in ATC (dedifferentiated); -log2FC = up in PTC. Writes ATC_vs_PTC_mesench_dediff_DESeq2.csv (Supp. Fig. 2F).
suppressMessages({library(DESeq2); library(tidyverse)})

DEDIR <- "data/revisions/epithelial_scsn_scvi_v5/mesench_ptc_atc_deseq2"

counts  <- read.csv(file.path(DEDIR, "pseudobulk_counts.csv"), row.names = 1, check.names = FALSE)
coldata <- read.csv(file.path(DEDIR, "coldata.csv"), row.names = 1)
counts  <- as.matrix(counts[, rownames(coldata)])
coldata$condition <- relevel(factor(coldata$condition), ref = "PTC")

dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = ~ condition)
dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "ATC", "PTC"))
df  <- as.data.frame(res) %>% rownames_to_column("gene") %>% filter(!is.na(padj))
write_csv(df, file.path(DEDIR, "ATC_vs_PTC_mesench_dediff_DESeq2.csv"))

goi <- c("TSHR","TG","PAX8","TPO","IL13RA2","TGFB1","FN1","VIM","MMP14","CD70")
cat("\n== expected markers ==\n")
print(df %>% filter(gene %in% goi) %>% arrange(log2FoldChange) %>%
        select(gene, log2FoldChange, padj) %>% mutate(across(where(is.numeric), ~signif(.,3))))
