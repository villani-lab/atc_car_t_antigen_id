"""Fig 2H — Guomics DIA-MS proteome heatmap. Square markers: color = median MS
intensity (log10, shared scale across genes), size = % of samples with detected protein.
Genes: housekeeping (B2M, ACTB, GAPDH) + targets IL13RA2, CD70, TMEM158, PTPRR.
Two panels: HEALTHY organ systems (Fig2H) and CANCERS (Fig2H_cancers)."""
import openpyxl, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import matplotlib.cm as cm, matplotlib.colors as mc
matplotlib.rcParams['pdf.fonttype'] = 42   # TrueType -> editable text in Illustrator (not per-glyph paths)
matplotlib.rcParams['ps.fonttype'] = 42

D   = "data/guomics_proteome"
FIG = f"{D}/figures"
GENES = ['B2M','ACTB','GAPDH','IL13RA2','TMEM158','FZD1','CD163L1','CD70']
TARGETS = ['IL13RA2','TMEM158','FZD1','CD163L1','CD70']
CMAP = mc.LinearSegmentedColormap.from_list('wor', ['#ffffff','#febd68','#9d0208'])

# ---- extract genes + metadata from the intensity matrix ----
wb = openpyxl.load_workbook(f"{D}/Protein intensity matrix.xlsx", read_only=True)
ws = wb[wb.sheetnames[0]]; it = ws.iter_rows(values_only=True); hdr = list(next(it))
def gcol(g):
    for i,h in enumerate(hdr):
        if h and str(h).split(' / ')[0]==g: return i
    return None
def mi(name):
    for i,h in enumerate(hdr):
        if h and name.lower()==str(h).lower(): return i
    return None
GI = {g:gcol(g) for g in GENES}
print("cols:", {g:(hdr[i] if i is not None else "MISSING") for g,i in GI.items()}, flush=True)
i_type,i_det,i_maj = mi('Sample type'), mi('Detailed tissue type'), mi('Adjusted major tissue type')
rows=[]
for r in it:
    d={'type':r[i_type],'tissue':r[i_det],'major':r[i_maj]}
    for g,i in GI.items(): d[g]= r[i] if i is not None else None
    rows.append(d)
wb.close(); df=pd.DataFrame(rows)
for g in GENES: df[g]=pd.to_numeric(df[g], errors='coerce')   # intensities read as object -> numeric (blanks->NaN)

def cancer_group(t):
    t=str(t).lower()
    if 'glioblastoma' in t: return 'Brain / glioma'
    if 'lymphoma' in t: return 'Lymphoma'
    if 'seminoma' in t or 'embryonal carcinoma' in t: return 'Germ-cell'
    if 'sarcoma' in t or 'stromal tumor' in t: return 'Sarcoma'
    if 'hepatocellular' in t: return 'Hepatocellular'
    if 'renal clear cell' in t: return 'Renal cell'
    if 'breast' in t: return 'Breast carcinoma'
    if 'thymoma' in t or 'thymic' in t: return 'Thymic'
    if 'thyroid' in t: return 'Thyroid carcinoma'
    if any(s in t for s in ['cervical','esophagus','tongue','laryngo','penis']): return 'Squamous cell ca.'
    if any(s in t for s in ['adenocarcinoma','pancreatic','gallbladder','cholangio','gastric','rectum',
                            'large intestine','endometrial','ovarian','fallopian','prostate']): return 'Adenocarcinoma'
    return 'Other cancer'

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

def rowgrp(r):
    if r['type']=='Fetal': return ('__drop__','fetal')
    if r['type'] in ('Tumor','Non-tumor'): return (cancer_group(r['tissue']),'cancer')
    if r['type']=='Normal': return (normal_system(r['major']),'normal')
    return ('__drop__','other')
df[['grp','cls']]=df.apply(lambda r: pd.Series(rowgrp(r)), axis=1)

# shared intensity color scale across all genes (log10, white=lowest)
allint = np.log10(pd.concat([df[g].dropna() for g in GENES]))
norm = mc.Normalize(allint.min(), allint.max())

def heatmap(cls, fname, title):
    sub = df[(df.cls==cls) & (df.grp!='__drop__')]
    Ntot = sub.groupby('grp').size()
    order = Ntot.index.tolist()
    # order rows by mean target detection desc (tissues with any target signal float to top)
    tfrac = {g: np.mean([sub[sub.grp==g][t].notna().mean() for t in TARGETS]) for g in order}
    order = sorted(order, key=lambda g:-tfrac[g])
    ny = len(order); nx = len(GENES)
    fig, ax = plt.subplots(figsize=(0.55*nx+3.0, 0.34*ny+1.6))
    for yi, g in enumerate(order[::-1]):        # first group at top
        d = sub[sub.grp==g]
        for xi, gene in enumerate(GENES):
            det = d[gene].notna(); frac = det.mean(); n = int(det.sum())
            if n==0: continue
            col = CMAP(norm(np.log10(d.loc[det,gene].median())))
            ax.scatter(xi, yi, s=frac*320+8, marker='s', c=[col], edgecolors='black', linewidths=0.7)
    ax.set_xticks(range(nx)); ax.set_xticklabels(GENES, rotation=45, ha='right', fontsize=11)
    ax.set_yticks(range(ny)); ax.set_yticklabels([f"{g}  (N={Ntot[g]})" for g in order[::-1]], fontsize=10)
    ax.set_xlim(-0.6, nx-0.4); ax.set_ylim(-0.6, ny-0.4)
    ax.axvline(2.5, color='grey', lw=0.8, ls='--')     # housekeeping | targets divider
    ax.set_aspect('equal'); ax.tick_params(length=0)
    for s in ax.spines.values(): s.set_visible(False)
    # color legend
    sm = cm.ScalarMappable(norm=norm, cmap=CMAP); sm.set_array([])
    cb = fig.colorbar(sm, ax=ax, shrink=0.4, pad=0.02); cb.set_label("median MS intensity (log10)", fontsize=9)
    # size legend
    for frac,lab in [(0.25,'25%'),(0.5,'50%'),(1.0,'100%')]:
        ax.scatter([],[], s=frac*320+8, marker='s', c='lightgrey', edgecolors='black', linewidths=0.7, label=lab)
    ax.legend(title='% detected', loc='upper left', bbox_to_anchor=(1.02,1.0), frameon=False, labelspacing=1.1, fontsize=9, title_fontsize=9)
    ax.set_title(title, fontsize=11)
    fig.savefig(f"{FIG}/{fname}.pdf", bbox_inches='tight')
    fig.savefig(f"{FIG}/{fname}.png", dpi=200, bbox_inches='tight'); plt.close()
    print(f"[SAVED] {fname}: {ny} groups", flush=True)

heatmap('normal','Fig2H_guomics_healthy','Fig 2H — Guomics DIA-MS proteome, HEALTHY organ systems\nsquare size = % samples detected · color = median MS intensity')
heatmap('cancer','Fig2H_guomics_cancers','Guomics DIA-MS proteome, CANCERS\nsquare size = % samples detected · color = median MS intensity')
print("[DONE]", flush=True)
