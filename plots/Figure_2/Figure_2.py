"""
Figure 2, Python panels (2B-2D). Run from the repository root:
    python plots/Figure_2/Figure_2.py            # all panels
    python plots/Figure_2/Figure_2.py 2B         # selected panels
Writes figures/Figure_2/. R panel (2A): Figure_2.R.
"""
import os, sys, gzip, io
import numpy as np, pandas as pd, scipy.sparse as sp
import anndata as ad, scanpy as sc
import openpyxl
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use("Agg")
sys.path.insert(0, "functions")
import pubstyle
import matplotlib.pyplot as plt
import matplotlib.cm as cm, matplotlib.colors as mc, matplotlib.transforms as mtransforms
from matplotlib.lines import Line2D
from matplotlib.collections import EllipseCollection
from PIL import Image

B = "data"
REV, HTA = f"{B}/revisions", f"{B}/HTA_build"
FIG = "figures/Figure_2"


def plain():
    """matplotlib defaults + editable PDF text (style of the 2C/2D panels)"""
    matplotlib.rcdefaults(); matplotlib.rcParams['pdf.fonttype'] = 42; matplotlib.rcParams['ps.fonttype'] = 42


# ---- 2B: candidates + reference genes across ATC / PTC / healthy thyroid epithelium, HTA immune cells, HTA non-immune
# cells of all organs (each pooled) and GTEx whole-blood bulk. Single-cell columns: size = % cells expressing, colour = mean
# log1p(CP100k) scaled 0..max per gene across the single-cell columns. GTEx bulk: fixed size, mean log2(CPM + 1) on its own
# green scale. Our cells = single-cell libraries of the epithelial object. HTA objects are streamed in row chunks.
def fig2B():
    pubstyle.apply()
    TARGETS = ['CD163L1', 'CD70', 'IL13RA2', 'TMEM158', 'FZD1']
    REFS = ['TG', 'TSHR', 'EPCAM', 'VCAN', 'FN1', 'PTPRC', 'B2M', 'GAPDH', 'ACTB']
    GENES = TARGETS + REFS
    LABEL = {'PTPRC': 'PTPRC (CD45)'}
    COLS = ['ATC', 'PTC', 'Healthy thyroid', 'HTA immune cells', 'HTA all organs', 'GTEx whole blood (bulk)']
    CHUNK = 200_000
    res = {}                                                             # column -> (pct, mean, n)


    def stats_dense(M):
        return 100 * (M > 0).mean(0), M.mean(0), M.shape[0]


    # ---- our epithelial cells
    A = ad.read_h5ad(f"{REV}/epithelial_scsn_scvi_v5/epithelial_scsn_annotated2.h5ad")
    A = A[A.obs['source'].astype(str) != 'RM_internal']                 # single-cell libraries only; nothing else removed
    t = A.obs[['condition', 'sample']].astype(str)
    miss = [g for g in GENES if g not in A.var_names]; assert not miss, f"missing in epi object: {miss}"
    C = A.layers['counts']; C = C if sp.issparse(C) else sp.csr_matrix(C)
    lib = np.asarray(C.sum(1)).ravel()
    E = np.log1p(np.asarray(A[:, GENES].layers['counts'].todense() if sp.issparse(A[:, GENES].layers['counts'])
                            else A[:, GENES].layers['counts']) / lib[:, None] * 1e5)
    del A, C
    for cond, col in [('ATC', 'ATC'), ('PTC', 'PTC'), ('healthy', 'Healthy thyroid')]:
        k = (t['condition'] == cond).values
        res[col] = stats_dense(E[k]); print(f"[EPI] {col}: {k.sum()} cells, {t.loc[k, 'sample'].nunique()} patients", flush=True)


    # ---- HTA objects (streamed) and GTEx bulk
    def stream(path, label):
        H = ad.read_h5ad(path, backed='r')
        vn = pd.Index(H.var_names.astype(str))
        miss_ = [g for g in GENES if g not in vn]
        gi = [vn.get_loc(g) for g in GENES if g in vn]
        s = np.zeros(len(gi)); nz = np.zeros(len(gi)); n = H.n_obs
        for a in range(0, n, CHUNK):
            X = H.X[a:min(a + CHUNK, n)]
            X = X[:, gi]; X = X.toarray() if sp.issparse(X) else np.asarray(X)
            s += X.sum(0); nz += (X > 0).sum(0)
        H.file.close()
        pct = pd.Series(100 * nz / n, index=[g for g in GENES if g in vn]).reindex(GENES)
        mean = pd.Series(s / n, index=[g for g in GENES if g in vn]).reindex(GENES)
        print(f"[{label}] {n:,} rows | missing genes {miss_}", flush=True)
        return pct.values, mean.values, n


    res['HTA immune cells'] = stream(f"{HTA}/healthy_immune_atlas.h5ad", 'HTA immune')
    res['GTEx whole blood (bulk)'] = stream(f"{HTA}/healthy_bulk_blood.h5ad", 'GTEx blood')
    res['HTA all organs'] = stream(f"{HTA}/healthy_atlas.h5ad", 'HTA all organs')

    # ---- table
    rows = []
    for col in COLS:
        pct, mean, n = res[col]
        for g, p_, m_ in zip(GENES, pct, mean):
            rows.append(dict(column=col, n=n, gene=g, pct_expressing=p_, mean_lognorm=m_))
    T = pd.DataFrame(rows)
    T['scaled'] = T.groupby('gene')['mean_lognorm'].transform(lambda v: (v - v.min()) / (v.max() - v.min() + 1e-12))
    T.round(4).to_csv(f"{FIG}/Fig2B_dot_table.csv", index=False)
    print(T.pivot(index='gene', columns='column', values='pct_expressing').reindex(index=GENES, columns=COLS).round(1).to_string(),
          flush=True)


    # ---- GTEx whole-blood bulk on its own scale (bulk detects nearly every gene; % > 0 and single-cell-style scaling mislead)
    Hb = ad.read_h5ad(f"{HTA}/healthy_bulk_blood.h5ad")
    vnb = np.asarray(Hb.var_names.astype(str))                           # GTEx symbols are not unique -> select by position
    dup = {g: int((vnb == g).sum()) for g in GENES if (vnb == g).sum() != 1}
    assert all(v > 0 for v in dup.values()), f"genes missing from GTEx bulk: {[g for g, v in dup.items() if v == 0]}"
    print(f"[GTEx bulk] genes with >1 row (first row used): {dup}", flush=True)
    Xb = Hb.X[:, [int(np.where(vnb == g)[0][0]) for g in GENES]]; Xb = Xb.toarray() if sp.issparse(Xb) else np.asarray(Xb)
    cpm = np.expm1(Xb) * 10                                               # X = log1p(counts per 1e5) -> CPM
    G = pd.DataFrame({'gene': GENES, 'mean_log2_cpm': np.log2(cpm + 1).mean(0), 'median_cpm': np.median(cpm, 0),
                      'pct_samples_cpm_ge1': 100 * (cpm >= 1).mean(0), 'n_samples': Hb.n_obs})
    del Hb
    G.round(3).to_csv(f"{FIG}/Fig2B_gtex_whole_blood_bulk_table.csv", index=False)
    print("[GTEx bulk] median CPM: " + ", ".join(f"{g} {v:.1f}" for g, v in zip(G['gene'], G['median_cpm'])), flush=True)
    BULK = 'GTEx whole blood (bulk)'
    SC = [c for c in COLS if c != BULK]
    T = T[T['column'].isin(SC)].copy()
    T['scaled'] = T.groupby('gene')['mean_lognorm'].transform(lambda v: v / (v.max() + 1e-12))   # 0..max (0 = no expression);
                                                        # min-max would force the lowest column white even where clearly expressed

    # ---- figure
    CMAP = mc.LinearSegmentedColormap.from_list('wor', ['#ffffff', '#febd68', '#9d0208'])
    GREEN = mc.LinearSegmentedColormap.from_list('wgreen', ['#ffffff', '#74c476', '#00441b'])
    gmax = float(np.ceil(G['mean_log2_cpm'].max()))
    xpos = {c: i + (0.6 if i >= 3 else 0) + (0.4 if i >= 5 else 0) for i, c in enumerate(COLS)}   # gaps: ours | atlases | bulk
    ypos = {g: -(i + (0.6 if i >= len(TARGETS) else 0)) for i, g in enumerate(GENES)}  # gap: antigens | references


    def size(p):
        return 1 + 0.55 * p                                                         # points^2, 0-100 % -> 1-56


    fig = plt.figure(figsize=(3.7, 4.0))
    ax = fig.add_axes([0.33, 0.22, 0.43, 0.64])
    for _, r in T.iterrows():
        ax.scatter(xpos[r['column']], ypos[r['gene']], s=size(r['pct_expressing']), c=[CMAP(r['scaled'])], edgecolors='black',
                   linewidths=0.35, zorder=3)
    for _, r in G.iterrows():
        ax.scatter(xpos[BULK], ypos[r['gene']], s=22, marker='o', c=[GREEN(r['mean_log2_cpm'] / gmax)], edgecolors='black',
                   linewidths=0.35, zorder=3)                              # fixed size: bulk has no per-cell detection
    ax.set_xticks([xpos[c] for c in COLS]); ax.set_xticklabels(COLS, rotation=45, ha='right', rotation_mode='anchor')
    ax.set_yticks([ypos[g] for g in GENES]); ax.set_yticklabels([LABEL.get(g, g) for g in GENES], fontstyle='italic')
    ax.set_xlim(-0.6, max(xpos.values()) + 0.6); ax.set_ylim(min(ypos.values()) - 0.6, 0.6)
    ax.tick_params(axis='both', length=2)
    hx = mtransforms.blended_transform_factory(ax.transData, ax.transAxes)
    ax.text(xpos['PTC'], 1.02, 'Tumour and\nhealthy thyroid', transform=hx, ha='center', va='bottom')
    ax.text(np.mean([xpos[c] for c in COLS[3:]]), 1.02, 'Healthy tissue\nreferences', transform=hx, ha='center', va='bottom')
    fy = mtransforms.blended_transform_factory(fig.transFigure, ax.transData)
    fig.text(0.03, (ypos[TARGETS[0]] + ypos[TARGETS[-1]]) / 2, 'Candidate antigens', transform=fy, rotation=90, ha='center',
             va='center', fontweight='bold')
    fig.text(0.03, (ypos[REFS[0]] + ypos[REFS[-1]]) / 2, 'Reference genes', transform=fy, rotation=90, ha='center', va='center',
             fontweight='bold')
    cax = fig.add_axes([0.82, 0.70, 0.022, 0.15])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=mc.Normalize(0, 1), cmap=CMAP), cax=cax, ticks=[0, 1])
    cb.set_label('Mean expression\n(fraction of gene max)', labelpad=2); cb.outline.set_linewidth(0.4); cb.ax.tick_params(length=1.5, width=0.4)
    hs = [Line2D([0], [0], marker='o', ls='', markerfacecolor='white', markeredgecolor='black', markeredgewidth=0.35,
                 markersize=np.sqrt(size(p)), label=f"{p}%") for p in (10, 50, 90)]
    fig.legend(handles=hs, title='% cells\nexpressing', loc='upper left', bbox_to_anchor=(0.79, 0.64), frameon=False,
               labelspacing=0.9, handletextpad=0.4, alignment='left')
    cax2 = fig.add_axes([0.82, 0.24, 0.022, 0.13])
    cb2 = fig.colorbar(plt.cm.ScalarMappable(norm=mc.Normalize(0, gmax), cmap=GREEN), cax=cax2, ticks=[0, gmax / 2, gmax])
    cb2.set_label('GTEx whole blood (bulk)\nlog2(CPM + 1); fixed size', labelpad=2); cb2.outline.set_linewidth(0.4)
    cb2.ax.tick_params(length=1.5, width=0.4)
    fig.savefig(f"{FIG}/Fig2B_targets_vs_healthy_dotplot.png", dpi=400)
    fig.savefig(f"{FIG}/Fig2B_targets_vs_healthy_dotplot.pdf"); plt.close(fig)
    print(f"[SAVED] {FIG}/Fig2B_targets_vs_healthy_dotplot", flush=True)

# ---- 2C: Guomics DIA-MS proteome, healthy organ systems. Square size = % samples detected, colour = median intensity (log10).
def fig2C():
    plain()
    D = "data/guomics_proteome"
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
    heatmap('normal', 'Fig2C_proteome_healthy', 'Guomics DIA-MS proteome, HEALTHY organ systems\nsquare size = % samples detected · color = median MS intensity')

# ---- 2D: ATC Visium sections (GSE250521): H&E and spot-level expression. The figure shows the H&E and IL13RA2 columns of two
# sections (cropped from this panel).
def fig2D():
    plain()
    VDATA = f"{REV}/GSE250521_ATC_visium"
    PEMT = ['SERPINE1','TGFBI','MMP10','LAMC2','P4HA2','PDPN','ITGA5','LAMA3','CDH13','TNC','MMP2','EMP3','INHBA','LAMB3','VIM']
    MYCAF = ['ACTA2','TAGLN','MYH11','POSTN','PDGFRB','MYL9']
    CMAP = mc.LinearSegmentedColormap.from_list('wor', ['#ffffff', '#febd68', '#9d0208'])


    def vec(a, g):
        if g not in a.var_names: return None
        x = a[:, g].X
        return np.asarray(x.todense()).ravel() if sp.issparse(x) else np.asarray(x).ravel()
    SL = ['ATC-1', 'ATC-2', 'ATC-3']
    COLS = [('H&E', 'he'), ('IL13RA2', 'gene'), ('CD70', 'gene'), ('p-EMT', 'score'),
            ('SERPINE1', 'gene'), ('PLAUR', 'gene'), ('CD68', 'gene'), ('myCAF', 'mycaf')]


    def he(s):
        with gzip.open(f"{VDATA}/{s}/raw/tissue_hires_image.png.gz", 'rb') as f:
            return np.array(Image.open(io.BytesIO(f.read())))


    def spots(ax, xy, diam, array=None, cmap=None, vmin=None, vmax=None, fc=None, ec='none', lw=0.0):
        e = EllipseCollection(diam, diam, 0, units='xy', offsets=xy, transOffset=ax.transData, edgecolors=ec, linewidths=lw)
        if array is not None: e.set_array(array); e.set_cmap(cmap); e.set_clim(vmin, vmax)
        else: e.set_facecolor(fc)
        ax.add_collection(e); return e


    GENE_CMAP = 'Reds'; SCORE_CMAP = 'RdBu_r'
    def colval(a, title, kind):
        if kind == 'score': return a.obs['pEMT_sc'].values
        if kind == 'mycaf': return a.obs['myCAF'].values
        return vec(a, title)

    # preload the 3 samples (+myCAF) and set a shared color limit per column (comparable across samples)
    AD = {}
    for s in SL:
        a = sc.read_h5ad(f"{VDATA}/processed/{s}.h5ad")
        sc.tl.score_genes(a, [g for g in MYCAF if g in a.var_names], score_name='myCAF', use_raw=False)
        AD[s] = a
    vmax_col = {}
    for ci, (title, kind) in enumerate(COLS):
        if kind == 'he': continue
        pooled = []
        for s in SL:
            v = colval(AD[s], title, kind)
            if v is None: continue
            pooled.append(np.abs(v) if kind in ('score', 'mycaf') else v[v > 0])
        pooled = np.concatenate(pooled) if pooled else np.array([1.0])
        vmax_col[ci] = float(np.nanpercentile(pooled, 98)) or 1.0

    fig, axes = plt.subplots(len(SL), len(COLS), figsize=(2.9 * len(COLS), 2.9 * len(SL)), squeeze=False)
    for ri, s in enumerate(SL):
        a = AD[s]
        xy = a.obsm['spatial'].astype(float); d, _ = cKDTree(xy).query(xy, k=2); diam = np.median(d[:, 1]) * 0.92
        img = he(s)
        for ci, (title, kind) in enumerate(COLS):
            ax = axes[ri][ci]
            if ri == 0: ax.set_title(title, fontsize=11)
            if ci == 0: ax.set_ylabel(s, fontsize=11)
            if kind == 'he':
                ax.imshow(img); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([]); continue
            mm = (xy.max(0) - xy.min(0)) * 0.03
            ax.set_xlim(xy[:, 0].min() - mm[0], xy[:, 0].max() + mm[0]); ax.set_ylim(xy[:, 1].min() - mm[1], xy[:, 1].max() + mm[1])
            ax.invert_yaxis(); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
            vm = vmax_col[ci]
            if kind in ('score', 'mycaf'):
                spots(ax, xy, diam, array=colval(a, title, kind), cmap=SCORE_CMAP, vmin=-vm, vmax=vm)
            else:
                v = colval(a, title, kind)
                if v is None: ax.text(0.5, 0.5, 'NA', ha='center', transform=ax.transAxes); continue
                nz = v > 0
                if (~nz).any(): spots(ax, xy[~nz], diam, fc='white', ec='#dddddd', lw=0.1)
                spots(ax, xy[nz], diam, array=v[nz], cmap=GENE_CMAP, vmin=0, vmax=vm)
    fig.suptitle('Figure 2: ATC Visium (GSE250521) — IL13RA2/CD70 vs p-EMT, SERPINE1, PLAUR, CD68, myCAF', y=1.0, fontsize=12)
    fig.tight_layout()
    # one colorbar under each data column (genes: log1p norm. expr 0->98pct shared across samples; scores: signature)
    for ci, (title, kind) in enumerate(COLS):
        if kind == 'he': continue
        vm = vmax_col[ci]
        if kind in ('score', 'mycaf'):
            sm = plt.cm.ScalarMappable(cmap=SCORE_CMAP, norm=mc.Normalize(-vm, vm)); lbl = 'signature score'
        else:
            sm = plt.cm.ScalarMappable(cmap=GENE_CMAP, norm=mc.Normalize(0, vm)); lbl = 'log1p norm. expr'
        sm.set_array([])
        pos = axes[-1][ci].get_position()
        cax = fig.add_axes([pos.x0 + pos.width * 0.12, pos.y0 - 0.030, pos.width * 0.76, 0.010])
        cb = fig.colorbar(sm, cax=cax, orientation='horizontal')
        cb.set_ticks([0 if kind not in ('score', 'mycaf') else -vm, vm] if kind not in ('score', 'mycaf') else [-vm, 0, vm])
        cb.ax.tick_params(labelsize=6, length=2, pad=1); cb.set_label(lbl, fontsize=6, labelpad=1)
    fig.savefig(f"{FIG}/Fig2D_visium_ATC_panel.pdf", bbox_inches='tight')
    fig.savefig(f"{FIG}/Fig2D_visium_ATC_panel.png", dpi=170, bbox_inches='tight'); plt.close()
    print("[visium] saved ATC-1/2/3 panel", flush=True)


PANELS = {'2B': fig2B, '2C': fig2C, '2D': fig2D}
if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    for k in [a.upper() for a in sys.argv[1:]] or PANELS:
        print(f"== panel {k}", flush=True); PANELS[k]()
