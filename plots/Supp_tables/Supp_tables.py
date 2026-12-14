"""
Supplementary Tables S6-S12 (Python). Run from the repository root:
    python plots/Supp_tables/Supp_tables.py            # all tables
    python plots/Supp_tables/Supp_tables.py S9 S10     # selected tables
Writes tables/. Tables S2-S5: Supp_tables.R. Table S1 (dataset list) is curated; Table S13 is from co-authors.
"""
import os, sys
import numpy as np, pandas as pd, h5py

REV = "data/revisions"
V5  = f"{REV}/epithelial_scsn_scvi_v5"
DE  = f"{REV}/dediff4_vs_HTA_v5"
GUO = "data/guomics_proteome"
OUT = "tables"

CLUST_MAP = {'1':'Thyrocytes','2':'Mesenchymal_dediff','3':'Mesenchymal_dediff_cycling',
             '4':'Squamous_transdiff','5':'ISG_high'}
CLUST_ORDER = ['Thyrocytes','Mesenchymal_dediff','Mesenchymal_dediff_cycling','Squamous_transdiff','ISG_high']

def cat_series(g):
    cats = [x.decode() if isinstance(x, bytes) else x for x in g['categories'][:]]
    codes = g['codes'][:]
    return pd.Categorical.from_codes(codes, cats)


# ---- S6: marker genes for the five epithelial subsets (AUROC; pseudobulk limma log2FC and BH-adjusted P), logFC > 0.5 & adj P < 0.1
def tableS6():
    p = f"{V5}/pseudobulk_markers_annot/epithelial_scsn_annot_markers.h5ad"
    f = h5py.File(p, "r")
    idx = f['var'].attrs.get('_index', 'index')
    genes = np.array([x.decode() if isinstance(x, bytes) else x for x in f['var'][idx][:]])
    cm = f['varm/cluster_markers'][:]     # structured array, fields '{c}:stat'
    f.close()
    blocks = {}
    for c, name in CLUST_MAP.items():
        auroc = cm[f'{c}:auroc']
        lfc   = cm[f'{c}:pseudobulk_log_fold_change']
        adj   = cm[f'{c}:pseudobulk_adj_p_val']
        d = pd.DataFrame({'genes': genes, 'auroc': auroc, 'pseudobulk_log2FC': lfc, 'adj_p_val': adj})
        d = d[(d['pseudobulk_log2FC'] > 0.5) & (d['adj_p_val'] < 0.1)].copy()
        d = d.sort_values('pseudobulk_log2FC', ascending=False).reset_index(drop=True)
        blocks[name] = d
        print(f"[S6] {name}: {len(d)} marker genes (pb limma logFC>0.5 & pb adj_p<0.1)", flush=True)
    maxlen = max(len(v) for v in blocks.values())
    wide = pd.concat({name: blocks[name].reindex(range(maxlen)) for name in CLUST_ORDER}, axis=1)
    wide.to_csv(f"{OUT}/TableS6_epithelial_subset_markers.csv")


# ---- S7: cell counts and percentages per donor x epithelial subset
def tableS7():
    f = h5py.File(f"{V5}/epithelial_scsn_annotated2.h5ad", "r")
    samp = cat_series(f['obs/sample']); annot = cat_series(f['obs/epi_v5_annot']); cond = cat_series(f['obs/condition'])
    f.close()
    df = pd.DataFrame({'Donor': samp.astype(str), 'Epithelial_annotation': annot.astype(str),
                       'condition': cond.astype(str)})
    cnt = df.groupby(['Donor', 'Epithelial_annotation']).size().rename('Counts').reset_index()
    tot = df.groupby('Donor').size().rename('Total_cells')
    condmap = df.drop_duplicates('Donor').set_index('Donor')['condition']
    cnt['Total_cells'] = cnt['Donor'].map(tot)
    cnt['Percentage'] = (cnt['Counts'] / cnt['Total_cells'] * 100).round(4)
    cnt['condition'] = cnt['Donor'].map(condmap)
    cnt['Epithelial_annotation'] = pd.Categorical(cnt['Epithelial_annotation'], CLUST_ORDER, ordered=True)
    cnt = cnt.sort_values(['condition', 'Donor', 'Epithelial_annotation'])
    cnt = cnt[['condition', 'Donor', 'Epithelial_annotation', 'Total_cells', 'Counts', 'Percentage']]
    print(f"[S7] {cnt['Donor'].nunique()} donors x {cnt['Epithelial_annotation'].nunique()} subsets -> {len(cnt)} rows", flush=True)
    cnt.to_csv(f"{OUT}/TableS7_epithelial_counts_by_donor.csv", index=False)


# ---- S8: ATC vs PTC within mesenchymal dedifferentiated cells (pseudobulk DESeq2; analysis/DE/mesench_ptc_atc_deseq2_v5.R)
def tableS8():
    d = pd.read_csv(f"{V5}/mesench_ptc_atc_deseq2/ATC_vs_PTC_mesench_dediff_DESeq2.csv")
    d = d.sort_values('log2FoldChange', ascending=False).reset_index(drop=True)
    print(f"[S8] ATC-vs-PTC Mesench_dediff DESeq2: {len(d)} genes", flush=True)
    d.to_csv(f"{OUT}/TableS8_ATC_vs_PTC_mesench_dediff_DESeq2.csv", index=False)


# ---- S9 / S10: candidate selection vs the Healthy Tissue Atlas (all dedifferentiated subsets, DESeq2; analysis/DE/dediff4_*).
# All tested genes kept; overexpressed_in_malignant_cells is a flag (log2FoldChange > 2 & adj P < 0.1 & coverage > 20%).
ATC_MIN_OFF_TUMOR = {'IL13RA2', 'CD70', 'TMEM158', 'PTPRR'}      # manual curation (original ATC candidate table)
ATC_PAST_CART     = {'IL13RA2', 'CD70'}                          # manual curation (original ATC candidate table)

def istrue(x):
    return x.astype(str).isin(['True', 'TRUE', 'true', '1'])

def build_candidates(tag, curated=False):
    d = pd.read_csv(f"{DE}/{tag}_vs_HTA_final_results.csv")
    d = d.rename(columns={'padj': 'adj_p_val', 'percent_non_zero_cells': 'expression_coverage'})
    d['surface_coding'] = istrue(d['surface_coding'])
    # keep ALL genes; overexpressed is a flag, not a filter
    d['overexpressed_in_malignant_cells'] = ((d['log2FoldChange'] > 2) & (d['adj_p_val'] < 0.1)
                                             & (d['expression_coverage'] > 20)).fillna(False)
    if curated:
        d['minimal_off_tumor_expression'] = d['gene'].isin(ATC_MIN_OFF_TUMOR)
        d['Past_CAR_T_exploration'] = d['gene'].isin(ATC_PAST_CART)
    else:
        d['minimal_off_tumor_expression'] = ''      # manual curation - PTC not yet annotated
        d['Past_CAR_T_exploration'] = ''
    # surface + overexpressed candidates float to the top, then everything else by LFC
    d = d.sort_values(['overexpressed_in_malignant_cells', 'surface_coding', 'log2FoldChange'],
                      ascending=[False, False, False]).reset_index(drop=True)
    cols = ['gene', 'baseMean', 'log2FoldChange', 'adj_p_val', 'expression_coverage',
            'overexpressed_in_malignant_cells', 'surface_coding',
            'minimal_off_tumor_expression', 'Past_CAR_T_exploration']
    d = d[cols]
    print(f"[{tag} candidates | dediff4] {len(d)} genes total ; "
          f"{int(d['overexpressed_in_malignant_cells'].sum())} overexpressed ; "
          f"{int((d['overexpressed_in_malignant_cells'] & d['surface_coding']).sum())} surface candidates", flush=True)
    return d


def tableS9():
    build_candidates('PTC', curated=False).to_csv(f"{OUT}/TableS9_PTC_candidate_selection.csv", index=False)


def tableS10():
    build_candidates('ATC', curated=True).to_csv(f"{OUT}/TableS10_ATC_candidate_selection.csv", index=False)


# ---- S11: raw DIA-MS protein intensities per sample for housekeeping proteins and the ATC candidates
def cancer_group(t):
    t = str(t).lower()
    if 'glioblastoma' in t: return 'Brain / glioma'
    if 'lymphoma' in t: return 'Lymphoma'
    if 'seminoma' in t or 'embryonal carcinoma' in t: return 'Germ-cell'
    if 'sarcoma' in t or 'stromal tumor' in t: return 'Sarcoma'
    if 'hepatocellular' in t: return 'Hepatocellular'
    if 'renal clear cell' in t: return 'Renal cell'
    if 'breast' in t: return 'Breast carcinoma'
    if 'thymoma' in t or 'thymic' in t: return 'Thymic'
    if 'thyroid' in t: return 'Thyroid carcinoma'
    if any(s in t for s in ['cervical', 'esophagus', 'tongue', 'laryngo', 'penis']): return 'Squamous cell ca.'
    if any(s in t for s in ['adenocarcinoma', 'pancreatic', 'gallbladder', 'cholangio', 'gastric', 'rectum',
                            'large intestine', 'endometrial', 'ovarian', 'fallopian', 'prostate']): return 'Adenocarcinoma'
    return 'Other cancer'

# same tissue -> organ-system mapping as Fig. 2C (plots/Figure_2/Figure_2.py, fig2C)
def normal_system(m):
    m=str(m).lower().strip()
    if 'heart' in m: return 'Heart'
    if 'parathyroid' in m or 'thyroid' in m: return 'Thyroid_gland'
    if 'throat' in m or 'epiglottis' in m: return 'Muscle'
    if 'smooth muscle' in m: return 'Smooth_muscle'
    if 'skeletal muscle' in m or m=='muscle': return 'Muscle'
    if 'bone marrow' in m: return 'Bone_marrow'
    if any(k in m for k in ['bone','cartilage','tendon','ligament','meniscus']): return 'Bone/Cartilage/Tendon'
    if 'spinal' in m: return 'Spinal_cord'
    if 'nerve' in m or 'plexus' in m: return 'Nerve'
    if 'brain' in m or 'cerebell' in m: return 'Brain'
    if 'testis' in m or 'seminiferous' in m: return 'Testis'
    if 'ovary' in m: return 'Ovary'
    if 'vagina' in m: return 'Vagina'
    if 'epididymis' in m or 'seminal vesicle' in m or 'cowper' in m: return 'Male_accessory_glands'
    if 'prostate' in m: return 'Prostate'
    if 'uterus' in m or 'cervix' in m: return 'Uterus'
    if 'fallopian' in m: return 'Fallopian_tube'
    if 'mammary' in m or 'breast' in m: return 'Mammary'
    if 'tonsil' in m: return 'Tonsil'
    if 'tear' in m: return 'Tear'
    if 'urine' in m: return 'Urine'
    if any(k in m for k in ['nose','olfactory','sinus','turbinate']): return 'Nose'
    if any(k in m for k in ['cochlea','tympanic','semicircular','otosteon','external ear','auditory']): return 'Ear'
    if any(k in m for k in ['eye','corneal','iris','sclera','crystalline']): return 'Eye'
    if any(k in m for k in ['skin','hair','nail']): return 'Skin'
    if 'liver' in m: return 'Liver'
    if 'gall' in m or 'bile' in m: return 'Gallbladder'
    if 'kidney' in m or 'renal' in m: return 'Kidney'
    if 'ureter' in m: return 'Ureter'
    if 'bladder' in m: return 'Bladder'
    if 'lung' in m: return 'Lung'
    if 'trachea' in m: return 'Trachea'
    if 'esophagus' in m: return 'Esophagus'
    if any(k in m for k in ['stomach','cardia','fundus','antrum','pylor']): return 'Stomach'
    if any(k in m for k in ['large intestine','ascending colon','rectum','sigmoid','transverse colon','appendix','cecum','colon']): return 'Large_intestine'
    if any(k in m for k in ['small intestine','duodenum','ileum','jejunum']): return 'Small_intestine'
    if 'pancreas' in m: return 'Pancreas'
    if 'spleen' in m: return 'Spleen'
    if 'thymus' in m: return 'Thymus'
    if 'lymph node' in m: return 'Lymph_node'
    if 'lymph vessel' in m or 'artery' in m or 'vein' in m: return 'Vasculature'
    if 'blood' in m: return 'Blood'
    if 'fat' in m or 'adipose' in m: return 'Fat'
    if 'tongue' in m: return 'Tongue'
    if 'salivary' in m or 'saliva' in m: return 'Salivary_gland'
    if 'adrenal' in m: return 'Adrenal_gland'
    if 'omentum' in m or 'pleura' in m: return 'Serous_membranes'
    return 'Other'

def tableS11():
    import openpyxl
    GENES = ['B2M', 'ACTB', 'GAPDH', 'IL13RA2', 'TMEM158', 'FZD1', 'CD163L1', 'CD70']
    wb = openpyxl.load_workbook(f"{GUO}/Protein intensity matrix.xlsx", read_only=True)
    ws = wb[wb.sheetnames[0]]; it = ws.iter_rows(values_only=True); hdr = list(next(it))
    def gcol(g):
        for i, h in enumerate(hdr):
            if h and str(h).split(' / ')[0] == g: return i
        return None
    def mi(name):
        for i, h in enumerate(hdr):
            if h and name.lower() == str(h).lower(): return i
        return None
    GI = {g: gcol(g) for g in GENES}
    i_type, i_det, i_maj = mi('Sample type'), mi('Detailed tissue type'), mi('Adjusted major tissue type')
    rows = []
    for r in it:
        d = {'sample_type': r[i_type], 'detailed_tissue': r[i_det], 'major_tissue': r[i_maj]}
        for g, i in GI.items(): d[g] = r[i] if i is not None else None
        rows.append(d)
    wb.close()
    df = pd.DataFrame(rows)
    for g in GENES: df[g] = pd.to_numeric(df[g], errors='coerce')

    def grp(r):
        if r['sample_type'] == 'Fetal': return ('fetal', 'fetal')
        if r['sample_type'] in ('Tumor', 'Non-tumor'): return (cancer_group(r['detailed_tissue']), 'cancer')
        if r['sample_type'] == 'Normal': return (normal_system(r['major_tissue']), 'normal')
        return ('other', 'other')
    gg = df.apply(lambda r: pd.Series(grp(r), index=['group', 'class']), axis=1)
    df = pd.concat([gg, df], axis=1)
    df = df[['class', 'group', 'sample_type', 'detailed_tissue', 'major_tissue'] + GENES]
    print(f"[S11] DIA-MS raw: {len(df)} samples x {len(GENES)} proteins", flush=True)
    df.to_csv(f"{OUT}/TableS11_DIA_MS_raw_intensities.csv", index=False)


# ---- S12: marker genes for the five ATC mesenchymal dedifferentiated sub-clusters (scanpy Wilcoxon one-vs-rest, BH),
# log2FC > 1 & adj P < 0.05
def tableS12():
    import scanpy as sc
    CL = 'clustM'
    ORDER = ['5', '4', '2', '1', '0']
    LFC, ADJ = 1.0, 0.05
    a = sc.read_h5ad(f"{V5}/atc_mesench_reembed.h5ad")
    # rebuild log1p-CP100K from raw counts so log2FC is well-defined (matches paper normalisation)
    a.X = a.layers['counts'].copy()
    sc.pp.normalize_total(a, target_sum=1e5); sc.pp.log1p(a)
    a.obs[CL] = a.obs[CL].astype(str)
    print("[S12] clustM sizes:", a.obs[CL].value_counts().to_dict(), flush=True)

    sc.tl.rank_genes_groups(a, CL, groups=ORDER, method='wilcoxon', use_raw=False, reference='rest')
    blocks = {}
    for c in ORDER:
        d = sc.get.rank_genes_groups_df(a, group=c).rename(
            columns={'names': 'genes', 'logfoldchanges': 'log2FC', 'pvals_adj': 'adj_p_val'})
        d = d[(d['log2FC'] > LFC) & (d['adj_p_val'] < ADJ)][['genes', 'log2FC', 'adj_p_val']]
        d = d.sort_values('log2FC', ascending=False).reset_index(drop=True)
        blocks[f'clustM_{c}'] = d
        print(f"[S12] clustM {c}: {len(d)} markers (log2FC>{LFC} & adj_p<{ADJ})", flush=True)

    cols = [f'clustM_{c}' for c in ORDER]
    maxlen = max(len(v) for v in blocks.values())
    wide = pd.concat({k: blocks[k].reindex(range(maxlen)) for k in cols}, axis=1)
    wide.to_csv(f"{OUT}/TableS12_ATC_subcluster_markers.csv")


TABLES = {'S6': tableS6, 'S7': tableS7, 'S8': tableS8, 'S9': tableS9, 'S10': tableS10, 'S11': tableS11, 'S12': tableS12}
if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    for k in [a.upper() for a in sys.argv[1:]] or TABLES:
        print(f"== table {k}", flush=True); TABLES[k]()
