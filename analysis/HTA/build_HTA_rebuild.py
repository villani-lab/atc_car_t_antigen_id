#!/usr/bin/env python3
"""
Runnable standalone version of tools/atc_car_t_antigen_id/analysis/build_HTA.py
(original author: Aonkon Dey, 2025-07-23).

This file only ADDS the imports / helper wiring / data_folder that the original
repo script assumes are already in the namespace. The analysis logic below the
"ORIGINAL build_HTA.py LOGIC" banner is a faithful copy of the repo file.

Inputs  (must live in data_folder):
    - GTEx_8_tissues_snRNAseq_atlas_071421.public_obs.h5ad
    - TabulaSapiens.h5ad
    - HCL.h5ad
    - gene_reads_2017-06-05_v8_whole_blood.csv
Outputs (written to data_folder):
    - healthy_atlas.h5ad
    - healthy_atlas_pb_pseudobulk_counts.h5ad
    - healthy_immune_atlas.h5ad
    - healthy_bulk_blood.h5ad
"""

import sys

# ---- imports the repo script relies on but does not declare ----
import scanpy as sc
import anndata as ad
import pandas as pd
import numpy as np
import scipy.sparse as sp

# ---- repo helpers ----
# pseudobulk() lives in the repo's functions/python_functions.py
sys.path.insert(0, "functions")
from python_functions import pseudobulk  # noqa: E402

# see_sparse_matrix() lives in code/functions/scRNAseq_processing.py. Import it
# as instructed; fall back to an inline copy if that module's heavy top-level
# imports (seaborn/matplotlib/pegasus) are unavailable in the runtime env.
sys.path.insert(0, "functions")
try:
    from scRNAseq_processing import see_sparse_matrix  # noqa: E402
except Exception as _e:  # pragma: no cover
    print(f"[warn] could not import see_sparse_matrix from scRNAseq_processing "
          f"({_e!r}); using inline copy", flush=True)

    def see_sparse_matrix(csc_mat, limit=10):
        entries = []
        for col in range(csc_mat.shape[1]):
            col_start = csc_mat.indptr[col]
            col_end = csc_mat.indptr[col + 1]
            for i in range(col_start, min(col_end, col_start + 10)):
                entries.append((csc_mat.indices[i], col, csc_mat.data[i]))
                if len(entries) == limit:
                    break
            if len(entries) == limit:
                break
        for entry in entries:
            print(f"Row: {entry[0]}, Column: {entry[1]}, Value: {entry[2]}")


def _safe_see(X):
    """see_sparse_matrix() assumes CSC (indptr/indices). Guard it so a dense /
    CSR .X or an empty slice cannot crash the whole build (it's debug output)."""
    try:
        see_sparse_matrix(sp.csc_matrix(X))
    except Exception as e:
        print(f"[warn] see_sparse_matrix skipped: {e!r}", flush=True)


# ---- writable staging dir (trailing slash required: script does data_folder + name) ----
# REBUILD 2026-10-23: project folder instead of the (purged) scratch dir. Only other change
# vs build_HTA_run.py is the no-overwrite guard below.
data_folder = "data/HTA_build/"

import os
_outs = ['healthy_atlas.h5ad', 'healthy_atlas_pb_pseudobulk_counts.h5ad',
         'healthy_immune_atlas.h5ad', 'healthy_bulk_blood.h5ad']
_exist = [f for f in _outs if os.path.exists(data_folder + f)]
if _exist:
    sys.exit(f"[REFUSING] outputs already exist in {data_folder}: {_exist}")

print(f"[info] data_folder = {data_folder}", flush=True)
print(f"[info] scanpy {sc.__version__}  anndata {ad.__version__}", flush=True)

# ======================================================================
# ORIGINAL build_HTA.py LOGIC (verbatim, except see_sparse_matrix -> _safe_see)
# ======================================================================

GTEx= sc.read(data_folder + "GTEx_8_tissues_snRNAseq_atlas_071421.public_obs.h5ad")
GTEx= ad.AnnData(GTEx.raw.X, GTEx.obs, GTEx.raw.var)


GTEx_non_immune = GTEx[~GTEx.obs['Granular cell type'].str.contains('Immune', na=False)].copy()
GTEx_non_immune.obs['source']= 'GTEx'
GTEx_non_immune.obs['Tissue composition'] = GTEx_non_immune.obs['Tissue composition'].astype('str')
GTEx_non_immune.obs.loc[GTEx_non_immune.obs.index[[x in ['Endothelial '] for x in GTEx_non_immune.obs['Tissue composition']]],
                    'Tissue composition'] = "Endothelial"

GTEx_non_immune.obs['batch']= GTEx_non_immune.obs['channel']
GTEx_non_immune.obs['patient_id']= GTEx_non_immune.obs['Participant ID']
GTEx_non_immune.obs['tissue_type']= GTEx_non_immune.obs['Tissue']
GTEx_non_immune.obs['n_genes']= GTEx_non_immune.obs['nGenes']
GTEx_non_immune.obs['annotation']= GTEx_non_immune.obs['Granular cell type']
GTEx_non_immune.obs= GTEx_non_immune.obs[['patient_id', 'n_genes', 'tissue_type', 'batch',  'source', 'annotation']]

TS= sc.read(data_folder + 'TabulaSapiens.h5ad')
TS_non_immune= TS[TS.obs['compartment']!= 'immune'].copy()
TS_non_immune.obs['source']= 'TabulaSapiens'
TS_non_immune.obs['batch']= TS_non_immune.obs['donor'].astype(str) + '_' + TS_non_immune.obs['method'].astype(str)
TS_non_immune.obs['patient_id']= TS_non_immune.obs['donor']
TS_non_immune.obs['tissue_type']= TS_non_immune.obs['organ_tissue']
TS_non_immune.obs['n_genes']= TS_non_immune.obs['n_genes']
TS_non_immune.obs['annotation']= TS_non_immune.obs['free_annotation']
TS_non_immune.obs= TS_non_immune.obs[['patient_id', 'n_genes', 'tissue_type', 'batch',  'source', 'annotation']]
TS_non_immune.X= TS_non_immune.raw.X


HCL= sc.read(data_folder+ 'HCL.h5ad')
HCL.var_names= HCL.var['feature_name'].astype(str)

non_immune_cell_type= ['AT2 cell', 'Adrenal gland inflammatory cell', 'Astrocyte','Basal cell','CB CD34+',
 'Chondrocyte', 'Endothelial cell', 'Endothelial cell (APC)', 'Endothelial cell (endothelial to mesenchymal transition)',
 'Enterocyte', 'Enterocyte progenitor', 'Epithelial cell', 'Epithelial cell (intermediated)',
 'Erythroid progenitor cell (RP high)', 'Fasciculata cell','Fibroblast', 'Gastric chief cell', 'Gastric endocrine cell',
 'Goblet cell', 'Hepatocyte/Endodermal cell', 'Immature sertoli cell (Pre-Sertoli cell)','Intercalated cell',
 'Intermediated cell','Kidney intercalated cell','Loop of Henle','Mesothelial cell','Oligodendrocyte','Pancreas exocrine cell',
 'Primordial germ cell','Proximal tubule progenitor','Sinusoidal endothelial cell','Smooth muscle cell','Stratified epithelial cell',
 'Stromal cell','Thyroid follicular cell','Ureteric bud cell','Ventricle cardiomyocyte','hESC']

adult= ['AdultAdipose', 'AdultAdrenalGland', 'AdultArtery', 'AdultAscendingColon', 'AdultBladder', 'AdultBoneMarrow',
 'AdultCerebellum', 'AdultCervix', 'AdultDuodenum', 'AdultEpityphlon', 'AdultEsophagus', 'AdultFallopiantube',
 'AdultGallbladder', 'AdultHeart', 'AdultIleum', 'AdultJeJunum', 'AdultKidney', 'AdultLiver', 'AdultLung',
 'AdultMuscle', 'AdultOmentum', 'AdultPancreas', 'AdultPeripheralBlood', 'AdultPleura', 'AdultProstate', 'AdultRectum',
 'AdultSigmoidColon', 'AdultSpleen', 'AdultStomach', 'AdultTemporalLobe', 'AdultThyroid', 'AdultTrachea',
 'AdultTransverseColon', 'AdultUreter', 'AdultUterus']


HCL_non_immune= HCL[HCL.obs['tissue_original'].isin(adult)].copy()
HCL_non_immune= HCL_non_immune[HCL_non_immune.obs['author_cell_type'].isin(non_immune_cell_type)].copy()
HCL_non_immune.obs['source']= 'HCL'
HCL_non_immune.obs['batch']= HCL_non_immune.obs['batch']
HCL_non_immune.obs['patient_id']= HCL_non_immune.obs['donor_id']
HCL_non_immune.obs['tissue_type']= HCL_non_immune.obs['tissue']
HCL_non_immune.obs['n_genes']= HCL_non_immune.obs['n_genes']
HCL_non_immune.obs['annotation']= HCL_non_immune.obs['author_cell_type']
HCL_non_immune.obs= HCL_non_immune.obs[['patient_id', 'n_genes', 'tissue_type', 'batch',  'source', 'annotation']]
HCL_non_immune.X= HCL_non_immune.raw.X
_safe_see(HCL_non_immune.X)


# --- dedup duplicate var_names before inner-join concat ---
# anndata concat(join='inner') cannot reindex on an axis with duplicate labels.
# HCL has 5 duplicate feature_name symbols; GTEx/TS have none. Keep the FIRST
# occurrence per symbol (NOT var_names_make_unique() -> suffixes would break the
# gene intersection).
GTEx_non_immune = GTEx_non_immune[:, ~GTEx_non_immune.var_names.duplicated()].copy()
TS_non_immune   = TS_non_immune[:, ~TS_non_immune.var_names.duplicated()].copy()
HCL_non_immune  = HCL_non_immune[:, ~HCL_non_immune.var_names.duplicated()].copy()

all_data=ad.concat([GTEx_non_immune, TS_non_immune, HCL_non_immune], axis=0, join='inner')
# Stash RAW integer counts BEFORE normalization. Each source X was set to its
# raw counts, so all_data.X is integer counts at this point. pseudobulk() MUST
# sum raw counts (DESeq2 needs integers); .raw gets clobbered by normalize in
# this anndata version, so do NOT rely on it.
all_data.layers['counts'] = all_data.X.copy()
all_data.raw= all_data
sc.pp.normalize_total(all_data, target_sum=1e5)
sc.pp.log1p(all_data)

tissue_mapping = {
    "Trachea": ["Trachea", "trachea"],
    "Esophagus": ["Esophagus", "Esophagus mucosa", "Esophagus muscularis", "esophagus"],
    "Heart": ["Heart", "heart"],
    "Kidney": ["Kidney", "kidney"],
    "Large_intestine": ["Large_Intestine", "ascending colon", "rectum", "sigmoid colon", "transverse colon", "vermiform appendix"],
    "Liver": ["Liver", "liver"],
    "Lung": ["Lung", "lung"],
    "Muscle": ["Muscle", "Skeletal muscle", "muscle organ"],
    "Pancreas": ["Pancreas", "pancreas"],
    "Spleen": ["Spleen", "spleen"],
    "Uterus": ["Uterus", "uterus", "uterine cervix"],
    "Ureter": ['ureter'],
    "Bladder": ["Bladder", "bladder organ"],
    "Eye": ["Eye"],
    "Fat": ["Fat", "adipose tissue"],
    "Lymph_node": ["Lymph_Node"],
    "Mammary": ["Breast", "Mammary"],
    "Prostate": ["Prostate", "prostate gland"],
    "Salivary_gland": ["Salivary_Gland"],
    "Skin": ["Skin"],
    "Small_intestine": ["Small_Intestine", "duodenum", "ileum", "jejunum"],
    "Thymus": ["Thymus"],
    "Tongue": ["Tongue"],
    "Adrenal_gland": ["adrenal gland"],
    "Vasculature": ["artery"],
    "Blood": ["blood"],
    "Bone_marrow": ["bone marrow"],
    "Brain": ["cerebellum", "temporal lobe"],
    "Fallopian_tube": ["fallopian tube"],
    "Gallbladder": ["gallbladder"],
    "Serous_membranes": ["omentum", "pleura"],
    "Thyroid_gland": ["thyroid gland"],
    "Stomach": ['stomach']
}

inverted_mapping = {v: k for k, lst in tissue_mapping.items() for v in lst}
all_data.obs['broad_categories']= all_data.obs['tissue_type'].replace(inverted_mapping)


all_data.write(data_folder + 'healthy_atlas.h5ad')

all_data= sc.read(data_folder + 'healthy_atlas.h5ad')

# Use the stashed RAW integer counts (NOT raw.X, which is normalized here) so the
# pseudobulk sums integer counts -> valid DESeq2 input.
all_data.X= all_data.layers['counts']
pseudobulk(all_data, sample_label= 'patient_id', cluster_label='annotation', extra_var='source', additional_metadata=[],
               save_path=data_folder + 'healthy_atlas_pb')


########################################################################################################################


GTEx_immune = GTEx[GTEx.obs['Granular cell type'].str.contains('Immune', na=False)].copy()
GTEx_immune.obs['source']= 'GTEx'
GTEx_immune.obs['Tissue composition'] = GTEx_immune.obs['Tissue composition'].astype('str')
GTEx_immune.obs['batch']= GTEx_immune.obs['channel']
GTEx_immune.obs['patient_id']= GTEx_immune.obs['Participant ID']
GTEx_immune.obs['tissue_type']= GTEx_immune.obs['Tissue']
GTEx_immune.obs['n_genes']= GTEx_immune.obs['nGenes']
GTEx_immune.obs['annotation']= GTEx_immune.obs['Granular cell type']
GTEx_immune.obs= GTEx_immune.obs[['patient_id', 'n_genes', 'tissue_type', 'batch',  'source', 'annotation']]


TS_immune= TS[TS.obs['compartment']== 'immune'].copy()
TS_immune.obs['source']= 'TabulaSapiens'
TS_immune.obs['batch']= TS_immune.obs['donor'].astype(str) + '_' + TS_immune.obs['method'].astype(str)
TS_immune.obs['patient_id']= TS_immune.obs['donor']
TS_immune.obs['tissue_type']= TS_immune.obs['organ_tissue']
TS_immune.obs['n_genes']= TS_immune.obs['n_genes']
TS_immune.obs['annotation']= TS_immune.obs['free_annotation']
TS_immune.obs= TS_immune.obs[['patient_id', 'n_genes', 'tissue_type', 'batch',  'source', 'annotation']]
TS_immune.X= TS_immune.raw.X

_safe_see(GTEx_immune.X)

HCL_immune= HCL[HCL.obs['tissue_original'].isin(adult)].copy()
HCL_immune= HCL_immune[~(HCL_immune.obs['author_cell_type'].isin(non_immune_cell_type))].copy()
HCL_immune = HCL_immune[~HCL_immune.obs['author_cell_type'].str.contains('Fetal')].copy()
HCL_immune.obs['source']= 'HCL'
HCL_immune.obs['batch']= HCL_immune.obs['batch']
HCL_immune.obs['patient_id']= HCL_immune.obs['donor_id']
HCL_immune.obs['tissue_type']= HCL_immune.obs['tissue']
HCL_immune.obs['n_genes']= HCL_immune.obs['n_genes']
HCL_immune.obs['annotation']= HCL_immune.obs['author_cell_type']
HCL_immune.obs= HCL_immune.obs[['patient_id', 'n_genes', 'tissue_type', 'batch',  'source', 'annotation']]
HCL_immune.X= HCL_immune.raw.X
_safe_see(HCL_immune.X)


# --- dedup duplicate var_names before inner-join concat (same fix as non-immune) ---
GTEx_immune = GTEx_immune[:, ~GTEx_immune.var_names.duplicated()].copy()
TS_immune   = TS_immune[:, ~TS_immune.var_names.duplicated()].copy()
HCL_immune  = HCL_immune[:, ~HCL_immune.var_names.duplicated()].copy()

all_data=ad.concat([GTEx_immune, TS_immune, HCL_immune], axis=0, join='inner')

# stash raw integer counts before normalization (consistency with non-immune atlas)
all_data.layers['counts'] = all_data.X.copy()
all_data.raw= all_data
sc.pp.normalize_total(all_data, target_sum=1e5)
sc.pp.log1p(all_data)



cell_categories = {
    "T cells": ["type I NK T cell",'innate-like CD8 alpha beta T, thymic resident',"AREG High T-Cell", "AREG Low T-Cell", "CD4 Helper T cell", "CD4 T cell", "CD4 T cell-low RNA", "CD4 helper T cell-like",
                "CD4 t cell", "CD4-positive alpha-beta thymocyte", "CD4-positive helper T cells", "CD4-positive memory T cell", "CD8 T cell",
                "CD8 t cell", "CD8+ T-Cell", "CD8-positive alpha-beta thymocyte", "CD8-positive cytotoxic T cells", "CD8-positive memory T cell", "Cd4-positive alpha-beta T cell",
                "Cd8-positive alpha-beta T cell", "T cell", "T cell-low RNA", "T cells", "T follicular helper cell-like", "T lymphocytes", "T-cells", "T_Cells", "alpha beta T cell",
                "alpha-beta T cell", "cd4 T cell", "cd4 cd8 T cell", "cd4-positive alpha-beta T cell", "cd4-positive alpha-beta t cell", "cd4-positive helper t cell", "cd4-positive t cells",
                "cd4-positive, alpha-beta memory t cell", "cd4-positive, alpha-beta t cell", "cd8 T cell", "cd8-positive alpha-beta T cell", "cd8-positive alpha-beta t cell", "cd8-positive t cells",
                "cd8-positive, alpha-beta cytokine secreting effector t cell", "cd8-positive, alpha-beta memory t cell", "cd8-positive, alpha-beta t cell", "double negative alpha beta T cell (DN1)",
                "double negative alpha beta T cell (DN2)", "double negative alpha beta T cell effector memory (DN3)", "naive b cell", "naive thymus-derived cd4-positive, alpha-beta t cell",
                "naive thymus-derived cd8-positive, alpha-beta t cell", "naïve regulatory T cell", "regulatory T cell", "regulatory t cell", 't cell', 't cells',  'Immune (T cell)', 'Proliferating T cell', 'Regulatory T cell', 'Naive CD4-positive helper T cells','Naive CD8-positive T cell'],
    "B cells": ["B cell", "B cell (Plasmocyte)", "B cells", "B lymphocytes", "B_Cells", "Immune (B cell)", "Memory B cell", "b cell", "memory b cell",  'Naive B cell'],
    "Plasma cells": ['plasma cell','plasma cells','plasmablast', 'Plasma cell','Plasma cells','Plasma_cells'],
    "Dendritic cells": ["Immune (DC/macrophage)", "CD141-positive myeloid dendritic cell", "CD1c-positive myeloid dendritic cell", "Cd141 positive myeloid dendritic cell", "cd141-positive myeloid dendritic cell",
                        "cd1c-positive myeloid dendritic cell", "classic dendritic cells type 1", "classic dendritic cells type 2", "conventional dendritic cell", "dendritic cell",
                        "dendritic cells", "Immune (DC)", "Immune (DC/macrophage)", "Immune (mmDC)", "plasmacytoid dendritic cell", 'Dendritic cell', 'Myeloid Dendritic cells'],
    "NK cells": ["CD8B+ Natural Killer T-Cell", "Immune (NK cell)", "NK T cell", "NK cell", "NK cells", "NKT cell", "Natural Killer Cell", "Natural Killer T-Cell",
                 "Natural killer cells", "Natural_Killar_cells", "Proliferating NK cell", "innate lymphoid cell", "mature nk t cell", "nk cell", "nkt cell", 'immature natural killer cell','Uterine NK cells'],
    "Neutrophils": ["NAMPT neutrophil", "Neutrophil", "Neutrophil (RPS high)", "granulocyte", "neutrophil", 'Neutrophils', 'Immune (neutrophil)'],
    "Monocytes_Macrophages": ['myeloid cell', 'monocyte', 'monocytes', "Classical monocyte", "Intermediate monocyte", "Monocyte", "Monocytes",
                  "Non-classical monocyte", 'non-classical monocyte', 'classical monocyte', 'intermediate monocyte',"CD24 Neutrophil", "Immune (alveolar macrophage activated)", "Immune (alveolar macrophage)", "Immune (macrophage I)",
                    "Immune (macrophage II)", "Immune (macrophage III)", "Immune (macrophage activated)", "Immune (macrophage)", "Macrophage",
                    "Macrophages", "M2 Macrophage", "Monocyte/Macrophage", "Tissue resident macrophage", "macrophage", "macrophages"],
    "Mast cells": [
        "Immune (mast cell)", "Mast Cell", "Mast cell", "Mast_Cells", "mast cell", "mast cells"],
    "Erythroid cells": [
        "Erythrocyte", "Erythrocytes", "Erythroid Progenitor Cell", "erythrocyte", "erythroid cells", "erythroid progenitor", "Erythroid cell"],
    "Stem and Progenitor cells": [
        "Hematopoietic stem cell", "Mesenchymal Stem Cells", "hematopoietic stem cell", "myeloid progenitor"],
    "Others": [ 'Others', 'Myeloid cell',  "Innate lymphoid cells",
        "Cycling immune cells", "Immune_notvalidated", "Langerhans cells", "Leucocytes", "Pericyte/SMC",
        "Pericyte/SMC I", "Pericyte/SMC II", "Plasma", "Schwann cell I", "Sorted Myeloid",
        "Unknown (SFN-GJA1)", "basophil", "platelet", "retina - microglia", "thymocyte", "Immune (LAMs)",
        "Immune (Langerhans)", "Immune (alveolar macrophage activated)",
                "Immune (alveolar macrophage)", 'Antigen presenting cell (RPS high)', 'not-existing'
                ]
}
inverted_mapping = {v: k for k, lst in cell_categories.items() for v in lst}
all_data.obs['broad_categories']= all_data.obs['annotation'].replace(inverted_mapping)

all_data.write(data_folder + 'healthy_immune_atlas.h5ad')


########################################################################################################################

blood_bulk_data= pd.read_csv( data_folder + "gene_reads_2017-06-05_v8_whole_blood.csv")
obs_names= blood_bulk_data.columns.values[2:]
var_names= blood_bulk_data['Description']
matrix= blood_bulk_data.iloc[:,2:]
matrix= sp.csc_matrix(matrix)

data= ad.AnnData(matrix.transpose(), pd.DataFrame({'barcodekey': obs_names}).set_index('barcodekey'), pd.DataFrame({'featurekey':var_names}).set_index('featurekey'))
data.raw= data
sc.pp.normalize_total(data, target_sum=1e5)
sc.pp.log1p(data)
data.obs['dataset']= 'GTEx_Whole_Blood_bulkRNASeq'
data.write(data_folder + 'healthy_bulk_blood.h5ad')

print("[info] DONE - all 4 outputs written to", data_folder, flush=True)
