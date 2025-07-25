import scanpy as sc
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp


data_folder= '/projects/home/adey01/projects/CAR_Surface_Target/paper_dump/'


def pseudobulk(data, sample_label, cluster_label, extra_var, additional_metadata, save_path):
    gene_sum_dict = {}
    cell_num_dict = {}

    for samp in set(data.obs[sample_label]):
        for clust in set(data.obs[cluster_label]):
            for third_var in set(data.obs[extra_var]):
                dat = data[(data.obs[sample_label] == samp) & (data.obs[cluster_label] == clust) & (
                            data.obs[extra_var] == third_var)]
                if len(dat) < 2:
                    continue
                key = "{samp}_{clust}_{third_var}".format(samp=samp, clust=clust, third_var=third_var)
                cell_num_dict[key] = {'n_cells': len(dat), 'cluster': clust, 'patient_id': samp, 'third_var': third_var}

                for var in additional_metadata:
                    unique_values = dat.obs[var].unique()
                    if len(unique_values) == 1:
                        cell_num_dict[key][var] = unique_values[0]

                count_sum = np.array(dat.X.sum(axis=0)).flatten()
                gene_sum_dict[key] = count_sum

    count_mtx = pd.DataFrame(gene_sum_dict, index=data.var_names)
    meta_mtx = pd.DataFrame.from_dict(cell_num_dict, orient='index')

    cols, index = count_mtx.index, count_mtx.columns
    meta_mtx.index = index
    adata = sc.AnnData(X=count_mtx.T, obs=meta_mtx, var=pd.DataFrame(index=cols))
    sc.write(f"{save_path}_pseudobulk_counts.h5ad", adata)
    print(f'Saved all files in {save_path}')

