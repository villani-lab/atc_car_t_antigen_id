

data= sc.read(f"{data_folder}/thyroid_cancer_epithelial_cells.h5ad")
data.X= data.raw.X
pseudobulk(data, sample_label= 'sample', cluster_label='cell_type',extra_var='condition', additional_metadata=['source', 'condition'],
               save_path=f"{data_folder}/thyroid_cancer_epithelial_cells_pb")

healthy= sc.read(f"{data_folder}/healthy_atlas_pb_pseudobulk_counts.h5ad")
atc_ptc= sc.read(f"{data_folder}/thyroid_cancer_epithelial_cells_pb_pseudobulk_counts.h5ad")


common_genes= list(set(healthy.var_names) & set(atc_ptc.var_names))

healthy= healthy[:, common_genes].copy()
atc_ptc= atc_ptc[:, common_genes].copy()

atc_ptc.obs['object']='epithelial'
healthy.obs['condition']= 'healthy'
healthy.obs['object']= 'HTA'

combined= ad.concat([healthy, atc_ptc], join='inner',axis=0)
combined.write(f"{data_folder}/thyroid_cancer_epithelial_cells_w_HTA_pb.h5ad")

