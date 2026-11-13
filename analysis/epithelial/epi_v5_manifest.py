"""
epi_v5 build — manifest & conservation check (barcodes only, backed reads).
Verifies epi_v4 (annotated2) DISJOINT-UNION doublets_v2 == V2 (all 121,962 v1 epi),
then builds the v5/doublet partition:
   immune_B  = Strategy-B cells (PTPRC+ & >=2 other) within Mesench_dediff
   epi_v5    = epi_v4  - immune_B
   doublets3 = doublets_v2 + immune_B
and re-checks epi_v5 DISJOINT-UNION doublets3 == V2.
"""
import pandas as pd
import anndata as ad

REV = "data/revisions"
V2   = f"{REV}/epithelial_scsn_scvi_v2/epithelial_scsn_integrated.h5ad"
EPI4 = f"{REV}/epithelial_scsn_scvi_v4/epithelial_scsn_annotated2.h5ad"
DB2  = f"{REV}/epithelial_scsn_scvi_doublets_v2/epithelial_scsn_integrated.h5ad"
PC   = f"{REV}/epi_v5_build/mesench_percell_immune.csv"

V5_DIR = f"{REV}/epithelial_scsn_scvi_v5"
D3_DIR = f"{REV}/epithelial_scsn_scvi_doublets_v3"
import os; os.makedirs(V5_DIR, exist_ok=True); os.makedirs(D3_DIR, exist_ok=True)

v2  = set(ad.read_h5ad(V2,   backed="r").obs_names)
e4  = set(ad.read_h5ad(EPI4, backed="r").obs_names)
d2  = set(ad.read_h5ad(DB2,  backed="r").obs_names)
print(f"[COUNTS] V2(v1 epi)={len(v2)}  epi_v4={len(e4)}  doublets_v2={len(d2)}", flush=True)

# --- check 1: epi_v4 + doublets_v2 partition V2 exactly ---
print("\n[CHECK 1] epi_v4 ⊎ doublets_v2 == V2 ?", flush=True)
print(f"  epi_v4 ∩ doublets_v2 overlap : {len(e4 & d2)}  (want 0)", flush=True)
print(f"  (epi_v4 ∪ doublets_v2)       : {len(e4 | d2)}  vs V2 {len(v2)}", flush=True)
print(f"  in V2 not covered            : {len(v2 - (e4 | d2))}", flush=True)
print(f"  covered not in V2            : {len((e4 | d2) - v2)}", flush=True)

# --- Strategy B immune set (within Mesench_dediff) ---
pc = pd.read_csv(PC, index_col=0)
mB = pc['PTPRC_pos'].astype(bool) & (pc['n_immune_pos'] >= 3)
immune = set(pc.index[mB.values])
print(f"\n[STRAT B] immune = {len(immune)}  (subset of epi_v4? {immune <= e4})", flush=True)
print(f"  immune ATC/PTC: {pc.loc[list(immune),'condition'].value_counts().to_dict()}", flush=True)

# --- orphan cells in V2 not in epi_v4 nor doublets_v2 (the 'Other' cells dropped at
#     v4 finalize) — excluded from epi, so they belong in the doublet compartment ---
orphans = v2 - e4 - d2
print(f"\n[ORPHANS] V2 cells in neither epi_v4 nor doublets_v2 = {len(orphans)} -> doublets", flush=True)

# --- build partition ---
epi_v5    = e4 - immune
doublets3 = d2 | immune | orphans
print(f"[BUILD] epi_v5={len(epi_v5)}  doublets_v3={len(doublets3)} "
      f"(= doublets_v2 {len(d2)} + immune {len(immune)} + orphans {len(orphans)})", flush=True)

# --- check 2: epi_v5 + doublets_v3 partition V2 exactly ---
print("\n[CHECK 2] epi_v5 ⊎ doublets_v3 == V2 (v1 epithelial) ?", flush=True)
print(f"  epi_v5 ∩ doublets_v3 overlap : {len(epi_v5 & doublets3)}  (want 0)", flush=True)
print(f"  epi_v5 + doublets_v3         : {len(epi_v5) + len(doublets3)}  vs V2 {len(v2)}", flush=True)
print(f"  (epi_v5 ∪ doublets_v3) == V2 : {(epi_v5 | doublets3) == v2}", flush=True)

# --- save barcode manifests ---
pd.Series(sorted(epi_v5)).to_csv(f"{V5_DIR}/epi_v5_barcodes.csv", index=False, header=False)
pd.Series(sorted(doublets3)).to_csv(f"{D3_DIR}/doublet_v3_barcodes.csv", index=False, header=False)
pd.Series(sorted(immune)).to_csv(f"{REV}/epi_v5_build/immune_stratB_barcodes.csv", index=False, header=False)
print(f"\n[SAVED] {V5_DIR}/epi_v5_barcodes.csv ({len(epi_v5)})", flush=True)
print(f"[SAVED] {D3_DIR}/doublet_v3_barcodes.csv ({len(doublets3)})", flush=True)
print(f"[SAVED] immune_stratB_barcodes.csv ({len(immune)})\n[DONE]", flush=True)
