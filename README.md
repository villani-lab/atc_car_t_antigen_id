# atc_car_t_antigen_id
CAR T therapy de novo antigen target identification project- ATC and PTC. Collaboration with the Jan Lab

## Layout

| Folder | Contents |
|---|---|
| [plots/Figure_1](plots/Figure_1) | Fig. 1C–L |
| [plots/Figure_2](plots/Figure_2) | Fig. 2A–D |
| [plots/Supp_Fig_1](plots/Supp_Fig_1) … [plots/Supp_Fig_5](plots/Supp_Fig_5) | Supplementary Figs. 1–5 |
| [plots/Supp_tables](plots/Supp_tables) | Supplementary tables |
| [analysis](analysis) | upstream processing: HTA, epithelial object, DE, trajectory, inferCNV, Visium |
| [functions](functions) | shared helpers (`R_functions.R`, `python_functions.py`, `scRNAseq_processing.py`, `pubstyle.py`) |
| `data/` | placeholder for the processed objects (not distributed) |

Each figure folder has a README mapping every panel to its script and output file. When one
script makes panels in several figures, it sits in the folder of the first figure that uses it
and the other READMEs point to it.

Run all scripts from the repository root. The code for the original submission is tagged
`original-submission`.
