# Trajectory (Fig. 1I–L, Supp. Fig. 2H, Supp. Fig. 4F)

Run from the repository root, in this order:

```bash
D=data/revisions/palantir_metacell/6_cells_noCCplus_clean

# 1. state space: HVGs (cell-cycle, proliferation and histone genes excluded), PCA, Harmony on sample
SPACE_OUT=$D/state_space CC_EXCLUDE=1 CC_EXTRA=1 \
EXCLUDE_CELLS=analysis/trajectory/ATC09_mucosal_cells_excluded.csv \
  python analysis/trajectory/epi_v5_pcaharmony_space.py

# 2. 20 patient-balanced draws, Palantir pseudotime, patient-level test
SPACE=$D/state_space/cell_space.h5ad N_SEEDS=20 \
  python analysis/trajectory/epi_v5_cell_balanced_patient_test.py

# 3. ForceAtlas2 layout + placement of the remaining cells (writes all_cells_fa_coordinates.csv, used by the figure scripts)
RUN_DIR=$D python analysis/trajectory/epi_v5_cells_fa_layout.py
```

Files
- `ATC09_mucosal_cells_excluded.csv`: the 62 cells removed before the state space (non-thyroid
  mucosal program, low counts), with the reason.
- `hvg_excluded_genes.csv`: the 375 genes excluded from HVG selection, with their category.
- `epi_v5_cells_streak_check.py`: characterises the excluded cells (marker DE); not needed to
  reproduce the figures.
