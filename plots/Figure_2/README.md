# Figure 2

Run every script from the repository root. DE inputs come from [analysis/DE](../../analysis/DE).

| Panel | Script | Output |
|---|---|---|
| 2A | `Rscript plots/Figure_2/paper_dotplots_dediff4.R scatter` | `data/revisions/epithelial_scsn_scvi_v5/figures/paper_dediff4/Fig2A_ATC_LFC_dotplot.pdf` |
| 2B | `paper_targets_vs_healthy_dotplot.py` | `data/revisions/paper_targets_vs_healthy/paper_targets_vs_healthy_dotplot.pdf` |
| 2C | `guomics_fig2h.py` | `data/guomics_proteome/figures/Fig2H_guomics_healthy.pdf` |
| 2D | `paper_Figure2_de_visium.py` | `data/revisions/epithelial_scsn_scvi_v5/figures/paper/Fig2_visium_ATC123_panel.pdf` (cropped to two sections) |

Notes
- `paper_dotplots_dediff4.R` takes one argument, `{scatter|epi|atlas|immune|clusters}`, and makes
  the dediff4 DE panels for both ATC and PTC. It also makes Supp. Fig. 3A–D and Supp. Fig. 4A–C, 4E.
- `paper_targets_vs_healthy_dotplot.py` writes `dot_table.csv` and `gtex_whole_blood_bulk_table.csv`;
  `REPLOT=1` redraws the figure from those tables without reading the h5ad objects.
