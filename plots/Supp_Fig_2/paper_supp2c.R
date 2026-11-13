## SuppFig2C only — TDS aggregate dotplot. Negative end darkened to #053061 (matches 2F/2G score colorbar).
suppressMessages({library(anndata); library(tidyverse)})
V5 <- "data/revisions/epithelial_scsn_scvi_v5"
FIG <- file.path(V5, "figures", "paper")
data <- read_h5ad(file.path(V5, "epithelial_scsn_annotated2.h5ad"), backed = "r")  # obs only; skip 6.4G X
tds  <- read.csv(file.path(V5, "figures", "TDS_singlecell_percell.csv"), row.names = 1)
m <- data$obs
m$TDS_sc <- tds[rownames(m), "TDS_sc"]
cond_lv  <- c("healthy", "PTC", "ATC")
clust_lv <- c("Thyrocytes", "Mesenchymal_dediff", "ISG_high", "Squamous_transdiff", "Mesenchymal_dediff_cycling")
m$condition <- factor(as.character(m$condition), levels = cond_lv)
agg <- m %>% group_by(condition, epi_v5_annot) %>% summarise(TDS = mean(TDS_sc), n = n(), .groups = "drop") %>%
  group_by(condition) %>% mutate(pct = n / sum(n) * 100) %>% ungroup()
agg$epi_v5_annot <- factor(as.character(agg$epi_v5_annot), levels = clust_lv)
rng <- range(agg$TDS)   # independent two-sided rescale so the most-negative dot reaches #053061 (dark blue)
p <- ggplot(agg, aes(x = epi_v5_annot, y = condition, size = pct, fill = TDS)) +
  geom_point(shape = 21, color = "black", stroke = 0.5) +
  scale_fill_gradientn(colours = c("#053061", "white", "#b2182b"),
                       values = scales::rescale(c(rng[1], 0, rng[2])), limits = rng, name = "mean TDS") +
  scale_size(range = c(1, 14), name = "% of condition") + scale_y_discrete(limits = rev(cond_lv)) +
  theme_classic(base_size = 13) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + xlab("") + ylab("")
ggsave(file.path(FIG, "SuppFig2C_TDS_aggregate_dotplot.pdf"), p, width = 7, height = 3.2)
system(paste0("pdftoppm -png -r 140 -singlefile '", file.path(FIG, "SuppFig2C_TDS_aggregate_dotplot"),
              ".pdf' '", file.path(FIG, "SuppFig2C_TDS_aggregate_dotplot"), "'"))
cat("[DONE SuppFig2C] low=#053061\n")
