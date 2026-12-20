#!/usr/bin/env python3
"""Comparative domain-profile Circos plots for selected adhesion-associated kinase
orthogroups and Rho signalling components. No changes to the input workbook.
Usage: python plot_kinase_rho_circos.py adhesome_candidates_list.xlsx
Dependencies: pandas, openpyxl, numpy, matplotlib.
"""
import argparse, re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import to_hex
from plot_family_groups import plot_labels
SPECIES=['Schistosoma '+s for s in ['mansoni','japonicum','haematobium','bovis','curassoni','intercalatum','rodhaini']]
ABBR=['Sm','Sj','Sh','Sb','Sc','Si','Sr']
OG='Orthology_Orthogroup'; FAM='putative_audited_family'; ARCH='Consolidated_architecture'
# Explicit comparative sets; includes all members of selected orthogroups.
# These are NOT a comprehensive kinome and are not new family assignments.
KINASES={
 'FAK':['OG0001773'], 'Src':['OG0001412','OG0001151'], 'Abl':['OG0001462'], 'Fes/Fps':['OG0001310'], 'Syk-related':['OG0001461'],
 'AKT':['OG0001291'], 'PDPK1':['OG0004014'], 'PKC':['OG0000691','OG0002164','OG0002554'], 'PKA':['OG0000605','OG0001922'],
 'ROCK':['OG0001041'], 'PAK':['OG0000309'], 'PKN':['OG0001296'], 'RAF/MLK':['OG0001501','OG0000974'],
 'MAPK':['OG0001268','OG0001358','OG0000662','OG0001414'], 'RSK/S6K':['OG0000472','OG0001316'], 'ILK (pseudo)':['OG0004142']}
RHO_CORE={'Rho GTPases':['OG0000157','OG0000915','OG0001002'],'ROCK':['OG0001041'],'PAK':['OG0000309'],'PKN':['OG0001296']}

def signature(s):
    if pd.isna(s) or not str(s).strip() or str(s).lower().startswith('no conserved domain'): return 'UNRESOLVED'
    s=re.sub(r'\s*\(\d+\s*[-–]\s*\d+\)\s*','',str(s))
    return ' → '.join(re.sub(r'\s+',' ',p).strip().lower() for p in s.split('->'))

def load(path):
    d=pd.read_excel(path,sheet_name='Audited_family_assignment',usecols=['Specie','protein_id',OG,FAM,ARCH,'Adhesome_tier'])
    if d.protein_id.isna().any() or d.protein_id.duplicated().any(): raise ValueError('Missing or duplicate protein IDs')
    if d[OG].isna().any() or d.Adhesome_tier.isna().any() or set(d.Specie)-set(SPECIES): raise ValueError('Missing orthogroup/tier or unexpected species')
    d['profile']=d[ARCH].map(signature); d['assigned']=~d.Adhesome_tier.str.startswith('Unassigned',na=False)
    return d

def select(d,groups):
    mapping={o:k for k,ogs in groups.items() for o in ogs}
    if len(mapping)!=sum(map(len,groups.values())): raise ValueError('Duplicate orthogroup in a panel')
    if set(mapping)-set(d[OG]): raise ValueError('Missing requested orthogroups: '+str(set(mapping)-set(d[OG])))
    q=d[d[OG].isin(mapping)].copy(); q['comparison_set']=q[OG].map(mapping)
    return q

def regulator_groups(d,kind):
    # Exact audited-label screen, then include other members of the selected OGs.
    p='RhoGEF|dual Rho/Ras' if kind=='GEF' else 'RhoGAP'
    g=d[d[FAM].str.contains(p,case=False,na=False)]
    groups={}
    for og,s in g.groupby(OG):
        names='; '.join(s[FAM].unique()).lower()
        if kind=='GEF':
            key=next((k for k,pattern in [('Trio/Kalirin','trio/kalirin'),('DOCK','dock'),('Vav','vav'),('SOS-like','sos-like'),('PIX','pix-family'),('Intersectin','intersectin'),('PLEKHG','plekhg'),('Ephexin','ephexin'),('Composite','flightless') ] if pattern in names),'Dbl / other GEF')
        else:
            key=next((k for k,pattern in [('GRAF','graf'),('srGAP','srgap'),('Chimerin','chimerin'),('MgcRacGAP','mgcracgap'),('MyTH4','myth4'),('SEC14','sec14'),('C2','c2-rhogap'),('PH','ph-rhogap'),('PF03114','pf03114'),('Exo/Endo','exo/endo')] if pattern in names),'Other RhoGAP')
        groups.setdefault(key,[]).append(og)
    return groups

def aggregate(q,groups):
    rows=[]
    for (family,og,p),g in q.groupby(['comparison_set',OG,'profile'],sort=False):
        r={'comparison_set':family,OG:og,'profile':p,'total':len(g),'assigned':int(g.assigned.sum()),'unassigned':int((~g.assigned).sum()),'audited_families':'; '.join(sorted(g[FAM].dropna().unique())), 'protein_ids':'; '.join(sorted(g.protein_id))}
        for species,a in zip(SPECIES,ABBR):
            z=g[g.Specie.eq(species)];r[a]=len(z);r[a+'_assigned']=int(z.assigned.sum());r[a+'_unassigned']=int((~z.assigned).sum())
        rows.append(r)
    f=pd.DataFrame(rows); f['order']=f.comparison_set.map({k:i for i,k in enumerate(groups)})
    f=f.sort_values(['order',OG,'total','profile'],ascending=[True,True,False,True]).drop(columns='order').reset_index(drop=True)
    f.insert(0,'profile_id',[f'P{i+1:02}' for i in range(len(f))]); assert f.total.sum()==len(q) and (f.assigned+f.unassigned==f.total).all() and (f[ABBR].sum(axis=1)==f.total).all()
    return f

def plot(f,stem,title,subtitle,out,dc,codes):
    n=len(f); maxd=max(len(p.split(' → ')) for p in f.profile); used=sorted({v for p in f.profile for v in p.split(' → ') if v!='UNRESOLVED'},key=lambda v:int(codes[v][1:]))
    fig=plt.figure(figsize=(19,12),facecolor='white'); ax=fig.add_axes([.015,.09,.65,.80],projection='polar'); ax.set_theta_zero_location('N');ax.set_theta_direction(-1);ax.set_axis_off()
    # Small gaps between family groups; all profiles occupy equal angular widths.
    ng=f.comparison_set.nunique(); gap=.027; step=(2*np.pi-ng*gap)/n
    starts=[]; cursor=gap/2
    for _,g in f.groupby('comparison_set',sort=False):
        for _ in range(len(g)): starts.append(cursor);cursor+=step
        cursor+=gap
    theta=np.array(starts)+step/2; r0=1.09; dr=min(.145,.98/maxd); outer=r0+maxd*dr; ogr=outer+.15; famr=ogr+.13
    ax.set_ylim(0,famr+.32)
    def bar(t,b,h,c,w=None): ax.bar(t,h,width=step*.97 if w is None else max(w,.00001),bottom=b,color=c,edgecolor='white',linewidth=.35,align='center')
    count_colors=['#eef1f4','#bbd7e7','#72afd0','#377dad','#14466e']; family_colors=plt.get_cmap('Set2').colors
    def rot(t):
        d=np.degrees(t)%360;return -d+180 if 90<d<270 else -d
    for i,(t,row) in enumerate(zip(theta,f.itertuples())):
        for j,a in enumerate(ABBR): bar(t,.30+j*.09,.083,count_colors[min(int(getattr(row,a)),4)])
        frac=row.assigned/row.total; w=step*.97
        if frac:bar(t-w/2+w*frac/2,.95,.095,'#2166ac',w*frac)
        if frac<1:bar(t+w/2-w*(1-frac)/2,.95,.095,'#d38a47',w*(1-frac))
        for j,v in enumerate(row.profile.split(' → ')):
            bar(t,r0+j*dr,dr*.93,dc.get(v,'#b8bdc4'))
            ax.text(t,r0+(j+.46)*dr,codes.get(v,'?'),ha='center',va='center',fontsize=5.4 if n>45 else 6.3,rotation=rot(t),color='#17212b',bbox={'facecolor':'white','edgecolor':'none','alpha':.74,'pad':.15})
        ax.text(t,outer+.06,row.profile_id,fontsize=6 if n>45 else 7,ha='center',va='center',rotation=rot(t))
    labels=plot_labels(f.comparison_set)
    for j,(fam,g) in enumerate(f.groupby('comparison_set',sort=False)):
        idx=g.index.to_numpy();lo=starts[idx[0]];hi=starts[idx[-1]]+step;t=(lo+hi)/2
        bar(t,famr,.09,family_colors[j%len(family_colors)],hi-lo-.004)
        ax.text(t,famr+.14,labels[fam],fontsize=7.5 if n>45 else 8.4,fontweight='bold',ha='center',va='center',rotation=rot(t),rotation_mode='anchor')
    for (_,og),g in f.groupby(['comparison_set',OG],sort=False):
        idx=g.index.to_numpy();lo=starts[idx[0]];hi=starts[idx[-1]]+step;t=(lo+hi)/2
        bar(t,ogr,.085,'#505c6b',hi-lo-.003)
        # Orthogroup number suffix is explicitly decoded in legend/CSV.
        ax.text(t,ogr+.04,og.replace('OG',''),ha='center',va='center',rotation=rot(t),fontsize=5.7 if n>45 else 6.7,color='white')
        ax.plot([lo,lo],[.29,famr+.09],color='#7d8793',lw=.45,alpha=.65)
    ax.text(0,0,'N → C\nDomain order\noutward',ha='center',va='center',fontsize=10,fontweight='bold')
    fig.text(.035,.962,title,fontsize=19,fontweight='bold',va='top');fig.text(.035,.925,f'{n} profiles · {f[OG].nunique()} orthogroups · {f.total.sum()} candidates | {subtitle}',fontsize=10.5,color='#45515e',va='top')
    x=.675;y=.87
    fig.text(x,y,'TRACKS · INSIDE → OUTSIDE',fontsize=11,fontweight='bold');y-=.027
    fig.text(x,y,'Sm · Sj · Sh · Sb · Sc · Si · Sr',fontsize=9.4);y-=.026
    for i,c in enumerate(count_colors):
        fig.add_artist(Rectangle((x+i*.049,y),.035,.014,transform=fig.transFigure,facecolor=c,edgecolor='#ccd0d4'));fig.text(x+i*.049+.0175,y-.017,str(i) if i<4 else '≥4',ha='center',fontsize=8)
    y-=.048;fig.text(x,y,'Blue: assigned   |   Orange: unassigned',fontsize=9.4);y-=.025
    fig.text(x,y,'Domain codes: ordered annotations, not length',fontsize=9.4);y-=.025
    fig.text(x,y,'P = profile; grey = OG number (prefix OG omitted)',fontsize=9.2);y-=.025
    fig.text(x,y,'Outer sectors = curated comparison groups',fontsize=9.2);y-=.043
    fig.text(x,y,'DOMAIN ANNOTATION KEY',fontsize=11,fontweight='bold');y-=.027
    # Legend in two columns if required; long annotation names wrapped via short code key.
    cols=2 if len(used)>25 else 1; per=int(np.ceil(len(used)/cols)); dy=min(.025,.52/max(per,1))
    import textwrap
    for i,v in enumerate(used):
        col=i//per; j=i%per; xx=x+col*.158; yy=y-j*dy
        fig.add_artist(Rectangle((xx,yy-.004),.012,.013,transform=fig.transFigure,facecolor=dc[v],edgecolor='#68727d',lw=.35))
        label=codes[v]+'  '+v
        if cols==2 and len(label)>34: label=label[:31]+'…'
        fig.text(xx+.016,yy,label,fontsize=7.5 if cols==2 else 8.5)
    if 'UNRESOLVED' in set(f.profile):fig.text(x,.105,'?  Unresolved domain annotation',fontsize=8.5,color='#555')
    fig.text(.035,.045,'Equal angle per orthogroup-specific profile. Candidate counts are not genome-wide gene copy numbers. Domain non-recovery is not demonstrated loss.',fontsize=9,color='#45515e')
    fig.text(.035,.025,'Full annotation labels, audited identities and protein accessions are provided in the companion CSV. Orthogroups may include unresolved or differently assigned members.',fontsize=9,color='#45515e')
    if out is None:
        return fig
    fig.savefig(out/f'{stem}.png',dpi=240);fig.savefig(out/f'{stem}.svg');plt.close(fig)

def main():
    p=argparse.ArgumentParser();p.add_argument('workbook');p.add_argument('--outdir',default='kinase_rho_circos_output');args=p.parse_args();out=Path(args.outdir);out.mkdir(parents=True,exist_ok=True)
    d=load(args.workbook)
    sets=[('kinase_circos','Comparative architectures of adhesion-associated kinase orthogroups','Selected kinase groups; ILK shown separately as a pseudokinase',KINASES),('rho_core_circos','Rho-family GTPases and selected kinase effectors','GTPases, ROCK, PAK and PKN are distinct molecular families',RHO_CORE),('rho_gef_circos','Comparative architectures of RhoGEF-associated orthogroups','Exchange-factor comparison, including SOS-like dual-GEF context',regulator_groups(d,'GEF')),('rho_gap_circos','Comparative architectures of RhoGAP-associated orthogroups','GTPase-activating protein comparison',regulator_groups(d,'GAP'))]
    panels=[]
    for stem,title,sub,groups in sets:
        q=select(d,groups);f=aggregate(q,groups);panels.append((stem,title,sub,f));f.to_csv(out/f'{stem}_profiles.csv',index=False)
    domains=sorted({v for _,_,_,f in panels for p in f.profile for v in p.split(' → ') if v!='UNRESOLVED'})
    # Consistent domain colours and codes across all figures.
    palette=list(plt.get_cmap('tab20').colors)+list(plt.get_cmap('tab20b').colors)+list(plt.get_cmap('tab20c').colors)
    dc={v:to_hex(palette[i%len(palette)]) for i,v in enumerate(domains)};codes={v:f'D{i+1:02}' for i,v in enumerate(domains)}
    pd.DataFrame({'domain_code':[codes[v] for v in domains],'annotation_label':domains,'colour':[dc[v] for v in domains]}).to_csv(out/'domain_dictionary.csv',index=False)
    summary=[]
    for stem,title,sub,f in panels:
        plot(f,stem,title,sub,out,dc,codes)
        for fam,g in f.groupby('comparison_set',sort=False):summary.append({'panel':stem,'comparison_set':fam,'orthogroups':g[OG].nunique(),'profiles':len(g),'candidates':g.total.sum(),'assigned':g.assigned.sum(),'unassigned':g.unassigned.sum()})
        print(stem,len(f),f[OG].nunique(),f.total.sum(),f.assigned.sum(),f.unassigned.sum(),flush=True)
    pd.DataFrame(summary).to_csv(out/'comparison_summary.csv',index=False)
if __name__=='__main__':main()
