#!/usr/bin/env python3
"""Orthogroup-level Circos-style plot for the Schistosoma adhesome library.
Usage: python plot_adhesome_circos.py adhesome_candidates_list.xlsx --outdir circos_output
Dependencies: pandas, openpyxl, numpy, matplotlib.
Counts represent unique candidate proteins, not genome-wide gene copy numbers.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch

SHEET = 'Audited_family_assignment'
OG = 'Orthology_Orthogroup'
REF = 'Orthology_reference_support'
HOG = 'Orthology_HOG_status'
SPECIES = {'Schistosoma mansoni':'Sm', 'Schistosoma japonicum':'Sj',
           'Schistosoma haematobium':'Sh', 'Schistosoma bovis':'Sb',
           'Schistosoma curassoni':'Sc', 'Schistosoma intercalatum':'Si',
           'Schistosoma rodhaini':'Sr'}
TIERS = {'Strict core adhesome','Core-supporting actin module','Structural adhesome',
         'Expanded regulatory module','Adhesome-associated extracellular remodelers',
         'Specialized downstream branch'}
UNASSIGNED = 'Unassigned/insufficient adhesome evidence'
REFERENCE = {'fhepatica':'P','clonorchis_sinensis':'P','trichobilharzia_regenti':'P'}
for species in ['Caenorhabditis_elegans','Drosophila_melanogaster']:
    REFERENCE['bench_'+species.lower()+'_'] = 'E'
for species in ['Canis_familiaris','Ciona_intestinalis','Danio_rerio','Gallus_gallus',
                'Homo_sapiens','Monodelphis_domestica','Mus_musculus','Pan_troglodytes',
                'Rattus_norvegicus','Tetraodon_nigroviridis']:
    REFERENCE['bench_'+species.lower()+'_'] = 'D'
# Ordered by primary class, then sub-class. P = external flatworm, E = ecdysozoan,
# D = deuterostome. All orthogroups already contain focal Schistosoma candidates.
CLASSES = {
    'PED': ('Broad bilaterian','P + E + D','#356D9C','#356D9C'),
    'ED': ('Broad bilaterian','E + D','#356D9C','#92B4D0'),
    'PE': ('Narrower metazoan','P + E (protostome)','#378D83','#378D83'),
    'E': ('Narrower metazoan','E only','#378D83','#81BDB0'),
    'PD': ('Narrower metazoan','P + D','#378D83','#21695D'),
    'D': ('Narrower metazoan','D only','#378D83','#B7DCD3'),
    'P': ('Putative Platyhelminthes-restricted','P only','#BF934E','#BF934E'),
    'NONE': ('Putative Schistosoma-restricted','Target-only HOG','#8561A5','#8561A5'),
    'UNKNOWN': ('Unresolved','Unresolved reference support','#9A9A9A','#9A9A9A')}
PROFILES = ['Conserved single-copy','Conserved multicopy','Variable multicopy',
            'Partial genus representation','Putative species-restricted']
PROFILE_COLORS = ['#4C78A8','#54A24B','#ECA82C','#B279A2','#E45756']
COUNT_LABELS = ['0','1','2','3','4','5–9','≥10']
BOUNDARIES = [-.5,.5,1.5,2.5,3.5,4.5,9.5,10.5]
ASSIGNED_COLORS = ['#F1F3F5','#DBE9F5','#B3D2E9','#81B0D2','#4F88B4','#235F93','#10395C']
UNASSIGNED_COLORS = ['#F1F3F5','#FCE3C7','#F5C38B','#EAA25D','#CF7835','#A9511C','#74330F']


def classify(ref, status):
    tokens = [t.strip().lower() for t in str(ref).split(';') if t.strip()] if pd.notna(ref) else []
    groups = set()
    for token in tokens:
        matches = [v for k,v in REFERENCE.items() if token == k or (k.startswith('bench_') and token.startswith(k))]
        if not matches:
            raise ValueError(f'Unknown reference label {token!r}; extend REFERENCE explicitly.')
        groups.update(matches)
    target_only = str(status).strip().lower() == 'target-only in sampled hog'
    if target_only and groups:
        raise ValueError('Target-only HOG has external reference support.')
    if groups:
        return ''.join(c for c in 'PED' if c in groups)
    return 'NONE' if target_only else 'UNKNOWN'


def profile(values):
    v = np.asarray(values)
    occupied = np.count_nonzero(v)
    if occupied == 1:
        return PROFILES[4]
    if occupied < len(SPECIES):
        return PROFILES[3]
    if np.all(v == 1):
        return PROFILES[0]
    if np.all(v == v[0]):
        return PROFILES[1]
    return PROFILES[2]


def aggregate(path, sheet):
    cols = [OG,REF,HOG,'Specie','protein_id','Adhesome_tier']
    df = pd.read_excel(path, sheet_name=sheet, usecols=cols)
    return aggregate_frame(df)


def aggregate_frame(frame):
    cols = [OG,REF,HOG,'Specie','protein_id','Adhesome_tier']
    df = frame.loc[:,cols].copy()
    for c in cols:
        df[c] = df[c].astype('string').str.strip().replace('',pd.NA)
    if df[[OG,HOG,'Specie','protein_id','Adhesome_tier']].isna().any().any():
        raise ValueError('Missing required metadata; resolve before plotting.')
    if df.duplicated('protein_id').any():
        raise ValueError('Duplicate protein IDs; reconcile before counting.')
    if not set(df['Specie']).issubset(SPECIES):
        raise ValueError(f'Unrecognised focal species: {set(df.Specie)-set(SPECIES)}')
    unexpected = set(df.Adhesome_tier) - TIERS - {UNASSIGNED,'Unassigned / insufficient adhesome evidence'}
    if unexpected:
        raise ValueError(f'Unrecognised Adhesome_tier values: {unexpected}')
    df['assignment'] = np.where(df.Adhesome_tier.isin(TIERS),'assigned','unassigned')
    df['tax_code'] = [classify(r,s) for r,s in zip(df[REF],df[HOG])]
    for c in [REF,HOG,'tax_code']:
        inconsistent = df.groupby(OG)[c].nunique(dropna=False)
        if (inconsistent > 1).any():
            raise ValueError(f'Inconsistent {c} within orthogroups: {list(inconsistent[inconsistent>1].index[:10])}')
    meta = df.groupby(OG)[[REF,HOG,'tax_code']].first()
    columns = pd.MultiIndex.from_product([SPECIES.keys(),['assigned','unassigned']])
    counts = (df.groupby([OG,'Specie','assignment']).size().unstack(['Specie','assignment'],fill_value=0)
              .reindex(index=meta.index,columns=columns,fill_value=0).astype(int))
    for sp, short in SPECIES.items():
        for state in ['assigned','unassigned']:
            meta[f'{short}_{state}'] = counts[(sp,state)]
        meta[f'{short}_total'] = meta[f'{short}_assigned'] + meta[f'{short}_unassigned']
    for state in ['assigned','unassigned','total']:
        meta[f'N_{state}'] = meta[[f'{s}_{state}' for s in SPECIES.values()]].sum(axis=1)
    meta['assigned_fraction'] = meta.N_assigned / meta.N_total
    meta['copy_profile'] = meta[[f'{s}_total' for s in SPECIES.values()]].apply(profile,axis=1)
    meta['taxonomic_classification'] = meta.tax_code.map(lambda x: CLASSES[x][0])
    meta['taxonomic_subclassification'] = meta.tax_code.map(lambda x: CLASSES[x][1])
    meta['sort_tax'] = meta.tax_code.map({k:i for i,k in enumerate(CLASSES)})
    meta['sort_profile'] = meta.copy_profile.map({k:i for i,k in enumerate(PROFILES)})
    meta = meta.reset_index().sort_values(['sort_tax','sort_profile','N_total',OG],ascending=[True,True,False,True]).drop(columns=['sort_tax','sort_profile']).reset_index(drop=True)
    if meta.N_total.sum() != len(df) or not (meta.N_total == meta.N_assigned + meta.N_unassigned).all():
        raise RuntimeError('Count reconciliation failed.')
    return meta


def plot(meta, out=None):
    # Angular width is proportional to orthogroup count, not protein count.
    # Extra spaces mark taxonomic boundaries; the large top gap labels tracks.
    codes = [k for k in CLASSES if (meta.tax_code == k).any()]
    gap = np.deg2rad(1.0)
    major_gap = np.deg2rad(2.1)
    seam = np.deg2rad(30)
    gaps = [major_gap if CLASSES[a][0]!=CLASSES[b][0] else gap for a,b in zip(codes,codes[1:])]
    unit = (2*np.pi-seam-sum(gaps))/len(meta)
    sectors = []
    t = seam/2
    for i,k in enumerate(codes):
        sub = meta.loc[meta.tax_code == k]
        edges = t + np.arange(len(sub)+1)*unit
        sectors.append((k,sub,edges))
        t = edges[-1] + (gaps[i] if i<len(gaps) else 0)
    assert np.isclose(t, 2*np.pi-seam/2)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none'})
    fig = plt.figure(figsize=(15,10),facecolor='white')
    ax = fig.add_axes([.025,.075,.65,.83],projection='polar')
    ax.set_theta_zero_location('N'); ax.set_theta_direction(-1)
    ax.set_ylim(0,1.05); ax.set_axis_off(); ax.grid(False)
    # Outer to inner: primary, subcategory, pooled assigned/unassigned,
    # paired tracks per species, then full-library copy profile.
    a_cmap = ListedColormap(ASSIGNED_COLORS); u_cmap = ListedColormap(UNASSIGNED_COLORS)
    norm = BoundaryNorm(BOUNDARIES, len(COUNT_LABELS))
    profile_cmap = ListedColormap(PROFILE_COLORS)
    profile_norm = BoundaryNorm(np.arange(-.5,len(PROFILES)+.5),len(PROFILES))
    def ring(edges, values, lo, hi, cmap, cnorm):
        ax.pcolormesh(edges,[lo,hi],np.asarray(values)[None,:],cmap=cmap,norm=cnorm,
                      shading='flat',edgecolors='none',antialiased=False)
    def band(edges, lo, hi, color):
        ax.bar(edges[0],hi-lo,width=edges[-1]-edges[0],bottom=lo,align='edge',color=color,linewidth=0)
    def label(text,r,fs=9):
        ax.text(0,r,text,ha='center',va='center',fontsize=fs,color='#26333D',fontweight='medium')
    for k,sub,edges in sectors:
        band(edges,.960,1.000,CLASSES[k][2]); band(edges,.912,.952,CLASSES[k][3])
        ring(edges,np.minimum(sub.N_assigned,10),.861,.904,a_cmap,norm)
        ring(edges,np.minimum(sub.N_unassigned,10),.814,.857,u_cmap,norm)
        for j,short in enumerate(SPECIES.values()):
            top=.800-j*.073
            ring(edges,np.minimum(sub[f'{short}_assigned'],10),top-.031,top,a_cmap,norm)
            ring(edges,np.minimum(sub[f'{short}_unassigned'],10),top-.064,top-.033,u_cmap,norm)
        ring(edges,sub.copy_profile.map({p:i for i,p in enumerate(PROFILES)}),.229,.278,profile_cmap,profile_norm)
    label('Taxon',.98); label('Subtype',.932); label('All A',.882); label('All U',.835)
    for j,short in enumerate(SPECIES.values()):
        label(short,.800-j*.073-.032)
    label('Profile',.253,8)
    ax.text(0,0,'Schistosoma\nadhesome',ha='center',va='center',fontsize=16,fontweight='bold',fontstyle='italic')
    ax.text(np.pi,.13,f'{len(meta):,} orthogroups\n{meta.N_total.sum():,} proteins',ha='center',va='center',fontsize=10,color='#40505D')
    #fig.text(.035,.952,'Taxonomic representation and candidate copy number',fontsize=21,fontweight='bold',color='#182C3B')
    #fig.text(.035,.917,'Comparative Schistosoma adhesome library • one angular unit per orthogroup',fontsize=11,color='#4E6271')
    leg = fig.add_axes([.69,.075,.29,.83]); leg.set_axis_off()
    y=1.0
    def text(s,x=0,ypos=None,**kw):
        leg.text(x,y if ypos is None else ypos,s,transform=leg.transAxes,va='top',**kw)
    def swatch(c,x,ypos,w=.035,h=.019):
        leg.add_patch(plt.Rectangle((x,ypos-h),w,h,transform=leg.transAxes,color=c,linewidth=0))
    text('Taxonomic classification',fontsize=12,fontweight='bold'); y-=.043
    for c in dict.fromkeys(CLASSES[k][0] for k in codes):
        ks=[k for k in codes if CLASSES[k][0]==c]
        n=int(meta.tax_code.isin(ks).sum())
        swatch(CLASSES[ks[0]][2],0,y); text(f'{c} ({n:,} OGs)',.05,fontsize=9); y-=.031
    y-=.013; text('Reference sub-classification',fontsize=12,fontweight='bold'); y-=.043
    for k in codes:
        swatch(CLASSES[k][3],0,y); text(f'{CLASSES[k][1]} ({(meta.tax_code==k).sum():,})',.05,fontsize=9); y-=.027
    text('P: external flatworms  E: Ecdysozoa\nD: Deuterostomia',fontsize=9,color='#53616C'); y-=.065
    text('Candidate copy number',fontsize=12,fontweight='bold'); y-=.041
    text('A: assigned (outer half)',fontsize=9); y-=.026
    for i,c in enumerate(ASSIGNED_COLORS): swatch(c,i*.105,y,.099,.023)
    y-=.03
    for i,s in enumerate(COUNT_LABELS): text(s,i*.105+.049,y,fontsize=8,ha='center')
    y-=.027; text('U: unassigned (inner half)',fontsize=9); y-=.026
    for i,c in enumerate(UNASSIGNED_COLORS): swatch(c,i*.105,y,.099,.023)
    y-=.03
    for i,s in enumerate(COUNT_LABELS): text(s,i*.105+.049,y,fontsize=8,ha='center')
    y-=.035
    text(f'A = {meta.N_assigned.sum():,}   |   U = {meta.N_unassigned.sum():,}',fontsize=10,fontweight='bold'); y-=.049
    text('Selected copy-number profile (A + U)',fontsize=12,fontweight='bold'); y-=.04
    for name,c in zip(PROFILES,PROFILE_COLORS):
        swatch(c,0,y); text(f'{name} ({(meta.copy_profile==name).sum():,})',.05,fontsize=9); y-=.027
    y-=.01
    text('Species tracks: outside to inside',fontsize=10,fontweight='bold'); y-=.032
    text('Sm mansoni · Sj japonicum · Sh haematobium\nSb bovis · Sc curassoni · Si intercalatum · Sr rodhaini',fontsize=8.5,color='#40505D')
    fig.text(.035,.035,'Counts are selected candidate-library representation, not genome-wide gene copy number. Zero may reflect non-recovery or filtering.',fontsize=9,color='#53616C')
    if out is None:
        return fig
    fig.savefig(out/'adhesome_circos.png',dpi=300,bbox_inches='tight',facecolor='white')
    fig.savefig(out/'adhesome_circos.svg',bbox_inches='tight',facecolor='white')
    plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('workbook',nargs='?',default='adhesome_candidates_list.xlsx')
    p.add_argument('--sheet',default=SHEET)
    p.add_argument('--outdir',default='circos_output')
    args=p.parse_args(); out=Path(args.outdir); out.mkdir(parents=True,exist_ok=True)
    meta=aggregate(args.workbook,args.sheet)
    meta.to_csv(out/'orthogroup_circos_data.csv',index=False)
    summary=meta.groupby(['taxonomic_classification','taxonomic_subclassification'],sort=False).agg(orthogroups=(OG,'size'),assigned=('N_assigned','sum'),unassigned=('N_unassigned','sum'),total=('N_total','sum')).reset_index()
    summary.to_csv(out/'taxonomic_summary.csv',index=False)
    print(summary.to_string(index=False))
    print(f'\n{len(meta):,} orthogroups; {meta.N_total.sum():,} unique proteins; {meta.N_assigned.sum():,} assigned; {meta.N_unassigned.sum():,} unassigned.')
    print(meta.copy_profile.value_counts().to_string())
    plot(meta,out)
    print(f'Outputs: {out.resolve()}')

if __name__ == '__main__': main()
