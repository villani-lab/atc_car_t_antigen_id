# Fig 1G — DESeq2 ATC vs PTC within Mesenchymal_dediff (epi_v5) pseudobulk volcano.
# +log2FC = up in ATC (dedifferentiated); -log2FC = up in PTC. (adapted from v4 script)
suppressMessages({library(DESeq2); library(tidyverse); library(ggrepel); library(scales)})

DEDIR <- "data/revisions/epithelial_scsn_scvi_v5/mesench_ptc_atc_deseq2"
FIG   <- "data/revisions/epithelial_scsn_scvi_v5/figures/paper"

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

LFC <- 1; P <- 0.05
df <- df %>% mutate(
  dir = case_when(padj < P & log2FoldChange >  LFC ~ "up in ATC",
                  padj < P & log2FoldChange < -LFC ~ "up in PTC",
                  TRUE ~ "ns"))
CUR <- c("TSHR","TG","PAX8","TPO","FOXE1","DIO2",
         "TGFB1","ZEB1","TWIST1","SNAI2","VIM","FN1","MMP14","POSTN","SPARC","COL1A1")
junk <- "^LINC|^A[CLP][0-9]{5}|\\.[0-9]+$|^MIR[0-9]|^SNOR|^Z[0-9]{5}|orf"
cand <- df %>% filter(!grepl(junk, gene))
top10 <- bind_rows(
  cand %>% filter(dir == "up in ATC") %>% arrange(padj) %>% head(10),
  cand %>% filter(dir == "up in PTC") %>% arrange(padj) %>% head(10))
cur <- cand %>% filter(gene %in% CUR, dir != "ns", !gene %in% top10$gene)
TOPCOL <- "black"; CURCOL <- "#984ea3"
cols <- c("up in ATC" = "#e41a1c", "up in PTC" = "#377eb8", "ns" = "grey80")
xbreaks <- c(-20, -10, -5, -2, -1, 0, 1, 2, 5, 10, 20)

p <- ggplot(df, aes(log2FoldChange, -log10(padj))) +
  geom_point(aes(color = dir), size = 1.2, alpha = 0.7) +
  scale_color_manual(values = cols, name = NULL) +
  geom_vline(xintercept = c(-LFC, LFC), lty = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(P), lty = "dashed", color = "grey40") +
  geom_point(data = top10, shape = 21, fill = NA, color = TOPCOL, size = 2.4, stroke = 0.5) +
  geom_point(data = cur,   shape = 21, fill = NA, color = CURCOL, size = 2.4, stroke = 0.8) +
  geom_label_repel(data = top10, aes(label = gene), color = TOPCOL,
                   size = 3, max.overlaps = Inf, force = 25, seed = 1,
                   min.segment.length = 0, segment.color = TOPCOL, label.size = 0.25) +
  geom_label_repel(data = cur, aes(label = gene), color = CURCOL, fontface = "bold",
                   size = 3, max.overlaps = Inf, force = 25, seed = 1,
                   min.segment.length = 0, segment.color = CURCOL, label.size = 0.25) +
  scale_x_continuous(trans = pseudo_log_trans(sigma = 1, base = 10), breaks = xbreaks) +
  labs(x = "log2 fold change (ATC / PTC)  [pseudo-log10 axis]", y = "-log10 adjusted p",
       title = "Fig 1G: Mesenchymal_dediff ATC vs PTC (pseudobulk DESeq2, epi_v5)",
       subtitle = "labels: black = top-10 DE per side  ·  purple = canonical thyroid/EMT markers") +
  theme_classic(base_size = 13)
ggsave(file.path(DEDIR, "volcano_ATC_vs_PTC_mesench_dediff.pdf"), p, width = 7.5, height = 6.2, dpi = 300)
ggsave(file.path(FIG,   "Fig1G_volcano_ATC_vs_PTC_mesench_dediff.pdf"), p, width = 7.5, height = 6.2, dpi = 300)
system(paste0("pdftoppm -png -r 140 -singlefile '", file.path(FIG, "Fig1G_volcano_ATC_vs_PTC_mesench_dediff"),
              ".pdf' '", file.path(FIG, "Fig1G_volcano_ATC_vs_PTC_mesench_dediff"), "'"))
cat("\n[SAVED] Fig1G volcano + CSV\n[DONE]\n")
