"""
ATC/PTC revisions — v4 MAIN EPITHELIAL. STEP 1 of 3: build the reshuffled cell set + HVG.

New epi cell set = (v3 kept cells minus v3 leiden cluster '15')
                   UNION (doublet-object leiden clusters {0,2,7,10,11}).
  v3 c15 (96 cells) -> moved OUT to doublets
  doublet {0,2,7,10,11} (7657 cells) -> moved IN to epi
  => 115,070 cells.

Gene filter (this run's new requirement): BEFORE HVG, drop from the candidate gene
pool all mitochondrial transcripts (MT-*), metallothioneins (MT1*/MT2A/MT3),
MTRNR*, and cytoplasmic ribosomal genes (RPS/RPL, excluding RPS6K* kinases).
Excluded genes are removed only from HVG selection; they stay in the object.

Same HVG conventions: seurat_v3 on raw counts, batch='sample', n_top=500,
drop <200-cell samples for HVG, escalate loess span on failure.
Run: CPU, brownlab_cpu_env.
"""
import os, sys
import pandas as pd
import scanpy as sc
import anndata as ad

REV     = "data/revisions"
V2      = f"{REV}/epithelial_scsn_scvi_v2/epithelial_scsn_integrated.h5ad"   # all 121962 epi cells + counts/raw
V3      = f"{REV}/epithelial_scsn_scvi_v3/epithelial_scsn_integrated.h5ad"
DB      = f"{REV}/epithelial_scsn_scvi_doublets/epithelial_scsn_integrated.h5ad"
OUT_DIR = f"{REV}/epithelial_scsn_scvi_v4"
HVG_CSV = os.path.join(OUT_DIR, "hvg_sample_500.csv")
BC_CSV  = os.path.join(OUT_DIR, "new_epi_barcodes.csv")

V3_MOVE_OUT = {"15"}                      # v3 clusters -> doublets
DB_MOVE_IN  = {"0", "2", "7", "10", "11"} # doublet clusters -> epi
HVG_BATCH_KEY, N_HVG, MIN_CELLS = "sample", 500, 200
SPAN_LADDER = [0.3, 0.5, 0.8, 1.0]
os.makedirs(OUT_DIR, exist_ok=True)

# -- Membership: compute the new epi barcode set from v3 + doublet obs -----------
print("[MEMBERSHIP] reading v3 + doublets obs", flush=True)
v3o = ad.read_h5ad(V3, backed="r").obs
dbo = ad.read_h5ad(DB, backed="r").obs
epi_to_doub = set(v3o.index[v3o["leiden_scvi_1.0"].astype(str).isin(V3_MOVE_OUT)])
doub_to_epi = set(dbo.index[dbo["leiden_scvi_1.0"].astype(str).isin(DB_MOVE_IN)])
new_epi = (set(v3o.index) - epi_to_doub) | doub_to_epi
print(f"[MEMBERSHIP] v3 kept {len(v3o)} - {len(epi_to_doub)} (c15) + {len(doub_to_epi)} (doublet moves) = {len(new_epi)}", flush=True)
pd.Series(sorted(new_epi)).to_csv(BC_CSV, index=False, header=False)
print(f"[SAVED] {BC_CSV}", flush=True)

# -- Load v2, subset to new epi cells ------------------------------------------
adata = ad.read_h5ad(V2, backed="r")
mask = adata.obs_names.isin(new_epi)
print(f"[SUBSET] {int(mask.sum())} / {adata.n_obs} cells", flush=True)
data = adata[mask].to_memory()
del adata
if "counts" not in data.layers:
    data.layers["counts"] = (data.raw[:, data.var_names].X.copy()
                             if data.raw is not None and data.raw.n_vars == data.n_vars else data.X.copy())

# -- Gene exclusion for the HVG pool -------------------------------------------
g = data.var_names.to_series()
excl_mito   = g.str.match(r"^MT-")
excl_metal  = g.str.match(r"^MT1[A-Z0-9]") | g.isin(["MT2A", "MT3"])
excl_mtrnr  = g.str.match(r"^MTRNR")
excl_ribo   = g.str.match(r"^RP[SL]\d") & ~g.str.match(r"^RPS6K")
excl = excl_mito | excl_metal | excl_mtrnr | excl_ribo
print(f"[GENEFILTER] excluding {int(excl.sum())} genes from HVG pool "
      f"(mito {int(excl_mito.sum())}, metallothionein {int(excl_metal.sum())}, "
      f"MTRNR {int(excl_mtrnr.sum())}, ribosomal {int(excl_ribo.sum())})", flush=True)
pool = data[:, ~excl.values].copy()
print(f"[GENEFILTER] HVG candidate pool: {pool.n_vars} genes (of {data.n_vars})", flush=True)

# -- Drop small samples for HVG ------------------------------------------------
sizes = pool.obs[HVG_BATCH_KEY].value_counts()
keep = sizes[sizes >= MIN_CELLS].index
print(f"[FILTER] samples {len(sizes)} -> keep {len(keep)} (>= {MIN_CELLS}); drop {int((sizes < MIN_CELLS).sum())} for HVG", flush=True)
pool = pool[pool.obs[HVG_BATCH_KEY].isin(keep)].copy()
print(f"[FILTER] HVG input: {pool.n_obs} cells x {pool.n_vars} genes, {pool.obs[HVG_BATCH_KEY].nunique()} samples", flush=True)

# -- seurat_v3 HVG with span escalation ----------------------------------------
chosen = None
for span in SPAN_LADDER:
    try:
        print(f"[HVG] seurat_v3 n_top={N_HVG} batch='{HVG_BATCH_KEY}' span={span} ...", flush=True)
        sc.pp.highly_variable_genes(pool, n_top_genes=N_HVG, flavor="seurat_v3",
                                    layer="counts", batch_key=HVG_BATCH_KEY, span=span)
        chosen = span; print(f"[HVG] SUCCESS at span={span}", flush=True); break
    except Exception as e:
        print(f"[HVG] FAILED at span={span}: {type(e).__name__}: {e}", flush=True)
if chosen is None:
    print("[HVG] ALL SPANS FAILED — needs manual intervention.", flush=True); sys.exit(2)

genes = pool.var_names[pool.var["highly_variable"]].tolist()
print(f"[HVG] selected {len(genes)} genes (span={chosen}); "
      f"MT/ribo among them: {sum(bool(excl[data.var_names.get_loc(x)]) for x in genes)} (should be 0)", flush=True)
pd.Series(sorted(genes)).to_csv(HVG_CSV, index=False, header=False)
print(f"[SAVED] {HVG_CSV}\n[DONE]", flush=True)
