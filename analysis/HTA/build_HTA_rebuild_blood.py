#!/usr/bin/env python3
"""
HTA REBUILD (2026-10-23) — healthy_bulk_blood.h5ad only.

build_HTA_rebuild.py (= build_HTA_run.py) wrote healthy_atlas / HTA pb / healthy_immune_atlas, then crashed in
this block (job 278011382): the GTEx v8 whole-blood file is GCT **v1.3** (header "#1.3"), whose table has THREE
leading columns (id, Name, Description), but the original code assumes the v1.2 layout (Name, Description), so
`iloc[:, 2:]` pulled the Description strings into the count matrix -> "scipy.sparse does not support dtype object".
No surviving script records how Aug-1 got past this (healthy_bulk_blood.h5ad existed then and fed Fig2D's
GTEx-blood companions), so it was presumably patched interactively.

This file = the original block VERBATIM except the leading-column offset 2 -> 3, guarded by an assert that the
first three columns are exactly id/Name/Description. Result = 755 GTEx whole-blood samples x genes, var =
Description (symbol), normalize_total(1e5) + log1p, obs['dataset'] — same object the original code intends.
Refuses to overwrite. Run: CPU, brownlab_cpu_env.
"""
import os, sys
import scanpy as sc
import anndata as ad
import pandas as pd
import scipy.sparse as sp

data_folder = "data/HTA_build/"
if os.path.exists(data_folder + 'healthy_bulk_blood.h5ad'):
    sys.exit(f"[REFUSING] {data_folder}healthy_bulk_blood.h5ad already exists")
print(f"[info] scanpy {sc.__version__}  anndata {ad.__version__}", flush=True)

blood_bulk_data= pd.read_csv( data_folder + "gene_reads_2017-06-05_v8_whole_blood.csv")
assert list(blood_bulk_data.columns[:3]) == ['id', 'Name', 'Description'], list(blood_bulk_data.columns[:3])   # GCT v1.3
N_LEAD = 3                                                                                                     # was 2 (GCT v1.2)
obs_names= blood_bulk_data.columns.values[N_LEAD:]
var_names= blood_bulk_data['Description']
matrix= blood_bulk_data.iloc[:,N_LEAD:]
print(f"[info] {matrix.shape[1]} samples x {matrix.shape[0]} genes | dtypes: {matrix.dtypes.value_counts().to_dict()}", flush=True)
matrix= sp.csc_matrix(matrix)

data= ad.AnnData(matrix.transpose(), pd.DataFrame({'barcodekey': obs_names}).set_index('barcodekey'), pd.DataFrame({'featurekey':var_names}).set_index('featurekey'))
data.raw= data
sc.pp.normalize_total(data, target_sum=1e5)
sc.pp.log1p(data)
data.obs['dataset']= 'GTEx_Whole_Blood_bulkRNASeq'
data.write(data_folder + 'healthy_bulk_blood.h5ad')

print(f"[info] DONE - healthy_bulk_blood.h5ad written ({data.n_obs} x {data.n_vars})", flush=True)
