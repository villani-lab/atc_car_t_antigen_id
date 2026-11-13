#!/usr/bin/env python3
"""
Helper functions
"""

import os
import pandas as pd
import numpy as np
import scanpy as sc
import anndata as ad
from scipy.io import mmread
from pathlib import Path
import seaborn as sns
import matplotlib.pyplot as plt
from scipy.sparse import csr_matrix

def create_hexbin_qc(adata, group_col, output_path, strict_lines=(500, 20), lenient_lines=None, col_wrap=3):
    """
    Create hexbin plot for QC metrics
    
    Parameters:
    -----------
    adata : AnnData
        Annotated data object
    group_col : str
        Column in adata.obs to facet by
    output_path : str
        Full path for output file (including filename)
    strict_lines : tuple
        (n_genes_threshold, percent_mito_threshold) for strict cutoff (red lines)
    lenient_lines : tuple or None
        (n_genes_threshold, percent_mito_threshold) for lenient cutoff (black lines)
    col_wrap : int
        Number of columns in facet grid
    """
    g = sns.FacetGrid(adata.obs, col=group_col, col_wrap=col_wrap,
                      height=4, aspect=1)
    g.map(plt.hexbin, 'n_genes_by_counts', 'pct_counts_mt', 
          bins='log', gridsize=50, xscale='log', edgecolors='none')
    
    for ax in g.axes.flat:
        # Strict lines (red)
        ax.axhline(y=strict_lines[1], color='red', linestyle='--', alpha=0.7, label='Strict')
        ax.axvline(x=strict_lines[0], color='red', linestyle='--', alpha=0.7)
        
        # Lenient lines (black)
        if lenient_lines is not None:
            ax.axhline(y=lenient_lines[1], color='black', linestyle='--', alpha=0.5, label='Lenient')
            ax.axvline(x=lenient_lines[0], color='black', linestyle='--', alpha=0.5)
        
        ax.tick_params(axis='both', which='major', labelsize=10)
    
    g.set_axis_labels('Number of Genes', 'Percent Mitochondrial')
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    plt.close()

def convert_10x_mtx(folder_path, output_name):
    """Convert 10X MTX format to AnnData"""
    print(f"Processing 10X format: {folder_path}")
    
    # Find the files (handle both .gz and uncompressed)
    matrix_file = None
    barcodes_file = None
    features_file = None
    
    for f in os.listdir(folder_path):
        if 'matrix.mtx' in f:
            matrix_file = os.path.join(folder_path, f)
        elif 'barcodes' in f:
            barcodes_file = os.path.join(folder_path, f)
        elif 'features' in f or 'genes' in f:
            features_file = os.path.join(folder_path, f)
    
    if not all([matrix_file, barcodes_file, features_file]):
        print(f"  ERROR: Missing required files in {folder_path}")
        return None
    
    # Read the data
    try:
        adata = sc.read_10x_mtx(folder_path, var_names='gene_symbols', cache=True)
        adata.write_h5ad(output_name)
        print(f"  ✓ Saved: {output_name}")
        return adata
    except Exception as e:
        print(f"  ERROR: {e}")
        return None

def convert_csv_dense(file_path, output_name):
    """Convert dense CSV format to AnnData"""
    print(f"Processing CSV: {file_path}")
    
    try:
        # Read CSV (cells as rows, genes as columns)
        df = pd.read_csv(file_path, index_col=0)
        
        # Create AnnData (transpose so cells are obs, genes are var)
        adata = ad.AnnData(X=df.values, obs=pd.DataFrame(index=df.index), 
                          var=pd.DataFrame(index=df.columns))
        adata.write_h5ad(output_name)
        print(f"  ✓ Saved: {output_name}")
        return adata
    except Exception as e:
        print(f"  ERROR: {e}")
        return None

def convert_separate_mtx(folder_path, output_name, prefix):
    """Convert MTX files with custom naming (e.g., GSM*_barcodes.tsv)"""
    print(f"Processing separate MTX format: {folder_path}")
    
    # Find files with the prefix
    files = [f for f in os.listdir(folder_path) if prefix in f]
    
    matrix_file = [f for f in files if 'matrix.mtx' in f]
    barcodes_file = [f for f in files if 'barcodes.tsv' in f]
    features_file = [f for f in files if 'features.tsv' in f]
    
    if not (matrix_file and barcodes_file and features_file):
        print(f"  ERROR: Missing files for {prefix}")
        return None
    
    try:
        # Read files
        X = mmread(os.path.join(folder_path, matrix_file[0])).T.tocsr()
        barcodes = pd.read_csv(os.path.join(folder_path, barcodes_file[0]), 
                              header=None, sep='\t')[0].values
        features = pd.read_csv(os.path.join(folder_path, features_file[0]), 
                              header=None, sep='\t')
        
        # Create AnnData
        adata = ad.AnnData(X=X, 
                          obs=pd.DataFrame(index=barcodes),
                          var=pd.DataFrame(index=features[0].values))
        
        if features.shape[1] > 1:
            adata.var['gene_ids'] = features[1].values
        
        adata.write_h5ad(output_name)
        print(f"  ✓ Saved: {output_name}")
        return adata
    except Exception as e:
        print(f"  ERROR: {e}")
        return None

def see_sparse_matrix(csc_mat, limit=10):
    entries = []
    for col in range(csc_mat.shape[1]):  # Iterate through columns
        col_start = csc_mat.indptr[col]
        col_end = csc_mat.indptr[col + 1]
        for i in range(col_start, min(col_end, col_start + 10)):
            row_index = csc_mat.indices[i]
            value = csc_mat.data[i]
            entries.append((row_index, col, value))
            if len(entries) == limit:
                break
        if len(entries) == limit:
            break
    for entry in entries:
        print(f"Row: {entry[0]}, Column: {entry[1]}, Value: {entry[2]}")

def cluster_markers(adata, cluster_col='leiden', de_res_key='de_res', sample_cov='sample_id', pseudobulk_markers=False, pseudobulk_savepath=None, pseudobulk_raw='counts', save_name=None):
    import pegasus as pg
    import pegasusio as io
    if save_name is None:
        save_name = cluster_col
    if cluster_col not in adata.obs.columns:
        raise ValueError(f'{cluster_col} is not in obs')
    data= io.MultimodalData(adata)
    if data.X.dtype != np.float32:
        data.X = csr_matrix(data.X, dtype=np.float32)
    print("Running single cell markers")
    pg.de_analysis(data, cluster=cluster_col, de_key=de_res_key)
    data= data.to_anndata()
    if pseudobulk_markers:
        print("Running pseudobulk markers")
        import pseudobulk as pb
        if data.raw is None:
            print("Creating adata.raw")
            data.raw= sc.AnnData(X=data[data.obs_names, data.var_names].layers[pseudobulk_raw].astype(np.float64),
                            obs=data.obs[[cluster_col, sample_cov]],
                            var=pd.DataFrame(index=data.var_names.values))
        pb.pseudobulk.calc_pseudobulk_stats(data, pseudobulk_savepath, save_name, cluster_col, sample_cov, de_res_key, oneAVAtab=True, save_format='h5ad', write_excel_files=False)
        print("Saving object")
        data= sc.read_h5ad(os.path.join(pseudobulk_savepath, f'{save_name}.h5ad'))
    return data

def subcluster(data, cluster, leiden_col, target_n=2, use_rep='X_resolVI', n_neighbors=30,
               start_res=0.5, step=0.1, max_iter=30):
    temp = data[data.obs[leiden_col].isin([cluster])].copy()
    temp.obs[leiden_col] = temp.obs[leiden_col].astype(str)
    sc.pp.neighbors(temp, use_rep=use_rep, n_neighbors=n_neighbors)
    res = start_res
    for i in range(max_iter):
        sc.tl.leiden(temp, resolution=res, key_added=leiden_col, flavor='igraph', n_iterations=-1)
        n_clusters = temp.obs[leiden_col].nunique()
        print(f"  res={res:.2f} -> {n_clusters} clusters (target={target_n})")
        if n_clusters == target_n:
            break
        elif n_clusters < target_n:
            res += step
        else:
            res -= step / 2
            step = step / 2
    temp.obs[leiden_col] = cluster + '_' + temp.obs[leiden_col].astype(str)
    data.obs.loc[temp.obs.index, leiden_col] = temp.obs[leiden_col]
    return data




