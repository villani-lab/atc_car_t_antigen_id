"""
Generic HVG step (v4 recipe) for a given barcode set. Usage:
    python reembed_hvg.py <BC_CSV> <OUT_DIR>
Replicates epithelial_hvg_v4.py exactly: gene filter (MT-*/metallothionein/MTRNR/
ribosomal excl RPS6K) removed from HVG pool, seurat_v3 n_top=500 batch='sample',
drop <200-cell samples for HVG, escalate loess span on failure. Source = V2 (all epi
cells + raw counts). CPU, brownlab_cpu_env.
"""
import os, sys
import pandas as pd
import scanpy as sc
import anndata as ad

BC_CSV, OUT_DIR = sys.argv[1], sys.argv[2]
REV = "data/revisions"
V2  = f"{REV}/epithelial_scsn_scvi_v2/epithelial_scsn_integrated.h5ad"
HVG_CSV = os.path.join(OUT_DIR, "hvg_sample_500.csv")
HVG_BATCH_KEY, N_HVG, MIN_CELLS = "sample", 500, 200
SPAN_LADDER = [0.3, 0.5, 0.8, 1.0]
os.makedirs(OUT_DIR, exist_ok=True)

bc = set(pd.read_csv(BC_CSV, header=None)[0].astype(str))
print(f"[LOAD] backed read V2; subset to {len(bc)} barcodes", flush=True)
adata = ad.read_h5ad(V2, backed="r")
data = adata[adata.obs_names.isin(bc)].to_memory(); del adata
print(f"[SUBSET] {data.n_obs} x {data.n_vars}", flush=True)
if "counts" not in data.layers:
    data.layers["counts"] = (data.raw[:, data.var_names].X.copy()
                             if data.raw is not None and data.raw.n_vars == data.n_vars else data.X.copy())

# -- Gene exclusion for the HVG pool (identical to v4) --
g = data.var_names.to_series()
excl_mito  = g.str.match(r"^MT-")
excl_metal = g.str.match(r"^MT1[A-Z0-9]") | g.isin(["MT2A", "MT3"])
excl_mtrnr = g.str.match(r"^MTRNR")
excl_ribo  = g.str.match(r"^RP[SL]\d") & ~g.str.match(r"^RPS6K")
excl = excl_mito | excl_metal | excl_mtrnr | excl_ribo
print(f"[GENEFILTER] excluding {int(excl.sum())} genes (mito {int(excl_mito.sum())}, "
      f"metal {int(excl_metal.sum())}, MTRNR {int(excl_mtrnr.sum())}, ribo {int(excl_ribo.sum())})", flush=True)
pool = data[:, ~excl.values].copy()
print(f"[GENEFILTER] HVG candidate pool: {pool.n_vars} of {data.n_vars} genes", flush=True)

sizes = pool.obs[HVG_BATCH_KEY].value_counts()
keep = sizes[sizes >= MIN_CELLS].index
print(f"[FILTER] samples {len(sizes)} -> keep {len(keep)} (>= {MIN_CELLS}); drop {int((sizes < MIN_CELLS).sum())}", flush=True)
pool = pool[pool.obs[HVG_BATCH_KEY].isin(keep)].copy()
print(f"[FILTER] HVG input: {pool.n_obs} cells x {pool.n_vars} genes, {pool.obs[HVG_BATCH_KEY].nunique()} samples", flush=True)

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
    print("[HVG] ALL SPANS FAILED", flush=True); sys.exit(2)

genes = pool.var_names[pool.var["highly_variable"]].tolist()
print(f"[HVG] selected {len(genes)} genes (span={chosen})", flush=True)
pd.Series(sorted(genes)).to_csv(HVG_CSV, index=False, header=False)
print(f"[SAVED] {HVG_CSV}\n[DONE]", flush=True)
