#!/usr/bin/env python3
"""Compare ordered, coordinate-normalised consolidated domain annotations.
One angular unit = one orthogroup-specific profile, not one protein.
Usage: python plot_adhesome_architecture_circos.py adhesome_candidates_list.xlsx
Requires pandas, openpyxl, numpy, matplotlib. No workbook changes.
"""
import argparse, re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
from plot_family_groups import plot_labels

SPECIES = ['Schistosoma '+s for s in ['mansoni','japonicum','haematobium','bovis','curassoni','intercalatum','rodhaini']]
ABBR = ['Sm','Sj','Sh','Sb','Sc','Si','Sr']
# Curated comparison sets; not new assertions of orthology or shared family identity.
GROUPS = {
 'Integrin α':['OG0000422','OG0001172'],
 'Kindlin':['OG0000774'],
 'FAK':['OG0001773'],
 'Parvin':['OG0000655','OG0006788'],
 'Ena/VASP':['OG0000727'],
 'Cortactin / ADF-H–SH3':['OG0002310','OG0003713'],
 'Tensin':['OG0000356','OG0007042','OG0003811'],
 'Paxillin / PDZ scaffolds':['OG0000097'],
}
OG='Orthology_Orthogroup'; FAM='putative_audited_family'; ARCH='Consolidated_architecture'

def signature(s):
    """Remove coordinate ranges ONLY, retain order and repeats, normalise case/space.
    Different annotation names are NOT silently treated as homologous domains.
    """
    if pd.isna(s) or not str(s).strip() or str(s).lower().startswith('no conserved domain'):
        return 'UNRESOLVED'
    s=re.sub(r'\s*\(\d+\s*[-–]\s*\d+\)\s*','',str(s))
    return ' → '.join(re.sub(r'\s+',' ',p).strip().lower() for p in s.split('->'))

def load(path):
    cols=['Specie','protein_id',OG,FAM,ARCH,'Adhesome_tier']
    d=pd.read_excel(path,sheet_name='Audited_family_assignment',usecols=cols)
    if d.protein_id.isna().any() or d.protein_id.duplicated().any(): raise ValueError('Missing or duplicate protein identifiers')
    if d[OG].isna().any(): raise ValueError('Missing orthogroup')
    if set(d.Specie)-set(SPECIES): raise ValueError('Unexpected species')
    if d.Adhesome_tier.isna().any(): raise ValueError('Missing functional tier')
    d['profile']=d[ARCH].map(signature)
    d['assigned']=~d.Adhesome_tier.str.startswith('Unassigned',na=False)
    return d

def aggregate(d,keys):
    rows=[]
    for key,g in d.groupby(keys,sort=False,dropna=False):
        row=dict(zip(keys,key if isinstance(key,tuple) else (key,)))
        row.update(total=len(g),assigned=int(g.assigned.sum()),unassigned=int((~g.assigned).sum()),audited_families='; '.join(sorted(g[FAM].dropna().unique())),protein_ids='; '.join(sorted(g.protein_id)))
        for s,a in zip(SPECIES,ABBR):
            q=g[g.Specie.eq(s)]; row[a]=len(q); row[a+'_assigned']=int(q.assigned.sum()); row[a+'_unassigned']=int((~q.assigned).sum())
        rows.append(row)
    return pd.DataFrame(rows)

def plot(f,out=None,domain_order=None):
    f=f.reset_index(drop=True).copy(); f['profile_id']=[f'P{i+1:02}' for i in range(len(f))]
    if out is not None:
        f.to_csv(out/'focused_architecture_profiles.csv',index=False)
    n=len(f); step=2*np.pi/n; theta=np.arange(n)*step+step/2
    domains=sorted(set(v for p in f.profile if p!='UNRESOLVED' for v in p.split(' → ')))
    # Fixed categorical colours; adjacent domains remain distinct via labels/legend.
    domain_order=domains if domain_order is None else domain_order
    cmap=plt.get_cmap('tab20'); palette=list(cmap.colors)+['#477e53','#835f35','#bc536a','#385a98']; dc={v:palette[i%len(palette)] for i,v in enumerate(domain_order)}
    codes={v:f'D{i+1:02}' for i,v in enumerate(domain_order)}
    if out is not None:
        pd.DataFrame({'domain_code':list(codes.values()),'annotation_label':list(codes)}).to_csv(out/'domain_dictionary.csv',index=False)
    maxd=max(len(p.split(' → ')) for p in f.profile); rstart=1.11; dr=.115
    outer=rstart+maxd*dr; famr=outer+.23
    fig=plt.figure(figsize=(17,12),facecolor='white'); ax=fig.add_axes([.02,.08,.66,.83],projection='polar'); ax.set_theta_zero_location('N'); ax.set_theta_direction(-1); ax.set_ylim(0,famr+.43); ax.set_axis_off()
    def bar(t,b,h,c,w=step*.95,edge='white'):
        ax.bar(t,h,width=w,bottom=b,color=c,edgecolor=edge,linewidth=.45,align='center')
    count_colors=['#edf0f2','#b9d5e8','#75a9ce','#3679a9','#14466e']; cc=ListedColormap(count_colors)
    # Seven aligned species tracks (inside to outside).
    for i,(t,row) in enumerate(zip(theta,f.itertuples())):
        for j,a in enumerate(ABBR): bar(t,.30+j*.09,.083,count_colors[min(int(getattr(row,a)),4)])
        # Functional assignment: proportional angular split, not a separate class of orthogroups.
        frac=row.assigned/row.total; w=step*.95
        if frac: bar(t-w/2+w*frac/2,.96,.095,'#23679a',w*frac)
        if frac<1: bar(t+w*frac/2,.96,.095,'#c8874b',w*(1-frac))
        p=row.profile
        for j,v in enumerate(p.split(' → ')):
            if v=='UNRESOLVED': bar(t,rstart+j*dr,dr*.92,'#aaa'); continue
            bar(t,rstart+j*dr,dr*.92,dc[v]); ax.text(t,rstart+j*dr+dr*.46,codes[v],fontsize=5.7,ha='center',va='center',color='black',bbox=dict(facecolor='white',alpha=.65,pad=.3,edgecolor='none'))
        ax.text(t,outer+.045,row.profile_id,ha='center',va='center',fontsize=7,fontweight='bold')
    # family arcs and orthogroup boundaries; profile order is explicit in CSV.
    family_colors=plt.get_cmap('Set2')
    labels=plot_labels(f.comparison_set)
    for k,(fam,g) in enumerate(f.groupby('comparison_set',sort=False)):
        idx=g.index.to_numpy(); t=(idx[0]+idx[-1]+1)/2*step; w=len(idx)*step-.018
        bar(t,famr,.105,family_colors(k%8),w)
        deg=np.degrees(t); rot=-deg; rot=rot+180 if 90<deg<270 else rot
        ax.text(t,famr+.23,labels[fam],ha='center',va='center',rotation=rot,rotation_mode='anchor',fontsize=8.5,fontweight='bold')
    for (_,og),g in f.groupby(['comparison_set',OG],sort=False):
        idx=g.index.to_numpy(); t=(idx[0]+idx[-1]+1)/2*step
        bar(t,famr-.075,.058,'#4e5966',len(idx)*step-.017)
        ax.text(t,famr-.046,og,color='white',fontsize=6,ha='center',va='center',rotation=((-np.degrees(t)+180) if 90<np.degrees(t)<270 else -np.degrees(t)))
        a=idx[0]*step; ax.plot([a,a],[.28,famr+.105],color='#6d7278',lw=.5,alpha=.6)
    ax.text(0,0,'N → C\nDomains outward',ha='center',va='center',fontsize=9,fontweight='bold')
    fig.text(.035,.96,'Comparative domain architecture of selected Schistosoma adhesome families',fontsize=18,fontweight='bold')
    fig.text(.035,.928,f'{len(f)} profiles · {f[OG].nunique()} orthogroups · {f.total.sum()} candidates | Equal angle per profile',fontsize=10,color='#555')
    x=.71; y=.88
    fig.text(x,y,'TRACKS (inside → outside)',fontsize=11,fontweight='bold'); y-=.027
    fig.text(x,y,'Sm · Sj · Sh · Sb · Sc · Si · Sr (copy number)',fontsize=9); y-=.028
    for i,c in enumerate(count_colors):
        fig.add_artist(plt.Rectangle((x+i*.044,y),.027,.013,transform=fig.transFigure,facecolor=c,edgecolor='#ccc')); fig.text(x+i*.044+.0135,y-.016,str(i) if i<4 else '≥4',fontsize=8,ha='center')
    y-=.049
    fig.text(x,y,'Blue: assigned   Orange: unassigned',fontsize=9); y-=.021
    fig.text(x,y,'Ordered domain annotation tiles (N → C)',fontsize=9); y-=.021
    fig.text(x,y,'P = profile ID; grey = orthogroup; outer = family set',fontsize=8.5); y-=.038
    fig.text(x,y,'DOMAIN ANNOTATION KEY',fontsize=11,fontweight='bold'); y-=.025
    for v in domains:
        fig.add_artist(plt.Rectangle((x,y-.003),.017,.013,transform=fig.transFigure,facecolor=dc[v],edgecolor='#777',lw=.3)); fig.text(x+.023,y,codes[v]+'  '+v,fontsize=8.2); y-=.0195
    fig.text(.035,.037,'Annotation profiles, not experimentally validated domain losses. Domain tiles show order and repeat count, not residue lengths. Full profile and protein IDs in companion CSV.',fontsize=9,color='#555')
    if out is None:
        return fig
    fig.savefig(out/'architecture_circos.png',dpi=300,bbox_inches='tight'); fig.savefig(out/'architecture_circos.svg',bbox_inches='tight'); plt.close(fig)

def main():
    p=argparse.ArgumentParser(); p.add_argument('workbook'); p.add_argument('--outdir',default='architecture_circos_output'); args=p.parse_args(); out=Path(args.outdir); out.mkdir(parents=True,exist_ok=True)
    d=load(args.workbook); a=aggregate(d,[OG,'profile']); a.to_csv(out/'all_orthogroup_architecture_profiles.csv',index=False)
    # Flag variation among resolved signatures; unresolved annotations are not a domain profile.
    resolved=d[d.profile.ne('UNRESOLVED')]; v=resolved.groupby(OG).profile.nunique(); variable=v[v>1].index
    a[a[OG].isin(variable)].to_csv(out/'variable_orthogroup_profiles.csv',index=False)
    # Exact audited labels across OGs; manually curated parent comparisons kept separate.
    fs=resolved.groupby(FAM).agg(orthogroups=(OG,'nunique'),profiles=('profile','nunique'),candidates=('protein_id','size')).reset_index(); fs=fs[(fs.orthogroups>1)&(fs.profiles>1)]; fs.to_csv(out/'variable_multi_orthogroup_families.csv',index=False)
    mapping={og:fam for fam,ogs in GROUPS.items() for og in ogs}; q=d[d[OG].isin(mapping)].copy(); q['comparison_set']=q[OG].map(mapping); f=aggregate(q,['comparison_set',OG,'profile']); f['order']=f.comparison_set.map({k:i for i,k in enumerate(GROUPS)}); f=f.sort_values(['order',OG,'total','profile'],ascending=[True,True,False,True]).drop(columns='order'); assert a.total.sum()==len(d) and f.total.sum()==len(q)
    plot(f,out); print(f'{len(d)} candidates; {len(variable)} orthogroups with >1 resolved annotation profile; {len(fs)} exact family labels across >1 orthogroup and >1 profile; focus {len(f)} profiles, {len(q)} proteins, {q[OG].nunique()} orthogroups')
if __name__=='__main__': main()
