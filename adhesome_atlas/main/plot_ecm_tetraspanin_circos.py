#!/usr/bin/env python3
"""ECM / extracellular and tetraspanin architecture Circos plots.
Usage: python plot_ecm_tetraspanin_circos.py adhesome_candidates_list.xlsx
Optional: --topology Topology_predictions.xlsx --outdir ecm_tetraspanin_circos_output
Requires pandas, openpyxl, numpy, matplotlib. Input workbooks are read-only.
All selected orthogroup members are retained, including unassigned candidates.
"""
import argparse
import re
from itertools import groupby
from pathlib import Path
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import to_hex
from plot_family_groups import plot_labels

OG='Orthology_Orthogroup'
FAM='putative_audited_family'
ARCH='Consolidated_architecture'
SPECIES=['Schistosoma '+s for s in ('mansoni','japonicum','haematobium','bovis','curassoni','intercalatum','rodhaini')]
ABBR=['Sm','Sj','Sh','Sb','Sc','Si','Sr']
TIERS={'Strict core adhesome','Core-supporting actin module','Structural adhesome','Expanded regulatory module','Adhesome-associated extracellular remodelers','Specialized downstream branch'}
UNASSIGNED='Unassigned / insufficient adhesome evidence'
# Explicit, workbook-audited comparison sets, not new orthology or secretion assignments.
# A: matrix-associated scaffolds and related extracellular ligand candidates.
SCAFFOLDS={
 'Collagen-related':['OG0000080','OG0001550','OG0009242','OG0013536','OG0014177'],
 'Laminin chains':['OG0000800','OG0001967','OG0002613'],
 'LamG-associated':['OG0000212','OG0000376','OG0005534','OG0018098'],
 'Hemicentin':['OG0000445'],
 'Perlecan-like':['OG0003633'],
 'Spondin-like':['OG0002969'],
 'Netrin-like':['OG0001196'],
 'Multi-EGF scaffold':['OG0000801'],
}
# B: remodelers and additional extracellular / receptor-like candidate groups.
REMODELERS={
 'ADAMTS-like':['OG0000364','OG0001765'],
 'ADAM-related':['OG0008490','OG0010175','OG0013065','OG0003998'],
 'MMP':['OG0008593'],
 'Tolloid-like':['OG0001075'],
 'Peroxidasin':['OG0000790'],
 'CUB-associated':['OG0001314','OG0007482','OG0008494','OG0011588'],
 'Ig / LDLa':['OG0006764','OG0001703'],
 'Lectin / Ig / FN3':['OG0000304'],
 'LRR / LamG':['OG0000899'],
}

def signature(s):
    """Remove residue coordinates only; preserve labels, order and multiplicity."""
    if pd.isna(s) or not str(s).strip() or str(s).lower().startswith('no conserved domain'):
        return 'UNRESOLVED'
    s=re.sub(r'\s*\(\d+\s*[-–]\s*\d+\)\s*','',str(s))
    tokens=[re.sub(r'\s+',' ',p).strip().lower() for p in re.split(r'\s*(?:->|→)\s*',s)]
    return ' → '.join(p for p in tokens if p) or 'UNRESOLVED'

def load(path,sheet):
    cols=['Specie','protein_id',OG,FAM,ARCH,'Adhesome_tier','Orthology_reference_support','Orthology_HOG_status']
    d=pd.read_excel(path,sheet_name=sheet,usecols=cols)
    for c in ('Specie','protein_id',OG,FAM,'Adhesome_tier'):
        d[c]=d[c].astype('string').str.strip().replace('',pd.NA)
    if d[['Specie','protein_id',OG,'Adhesome_tier']].isna().any().any() or d.protein_id.duplicated().any():
        raise ValueError('Missing required identifiers/tier or duplicate protein IDs.')
    if set(d.Specie)-set(SPECIES): raise ValueError('Unexpected species: '+str(set(d.Specie)-set(SPECIES)))
    unknown=set(d.Adhesome_tier)-TIERS-{UNASSIGNED}
    if unknown: raise ValueError('Unrecognised tier labels: '+str(unknown))
    d['profile']=d[ARCH].map(signature)
    d['assigned']=d.Adhesome_tier.isin(TIERS)
    return d

def attach_topology(d,path):
    """Optional independent topology predictions. No inferred secretion or loop annotation."""
    if path is None:
        d['topology_matched']=False; d['tm_count']=np.nan; d['signalp_sp']=pd.NA
        return d
    cols=['protein_id','DeepTMHMM_summary','SignalP_prediction','DeepLoc_Localizations']
    t=path.loc[:,cols].copy() if isinstance(path,pd.DataFrame) else pd.read_excel(path,sheet_name='Topology_predictions',usecols=cols)
    if t.protein_id.isna().any() or t.protein_id.duplicated().any(): raise ValueError('Topology identifiers must be unique and present.')
    t['tm_count']=t.DeepTMHMM_summary.fillna('').astype(str).str.count(r'\bTM\s+\d+\s*[-–]\s*\d+')
    t['signalp_sp']=t.SignalP_prediction.map({'SP':True,'OTHER':False}).astype('boolean')
    t['topology_matched']=True
    d=d.merge(t,on='protein_id',how='left',validate='one_to_one')
    d['topology_matched']=d.topology_matched.eq(True)
    return d

def tax_class(ref,status):
    if pd.isna(ref) or not str(ref).strip():
        return 'Target-only HOG' if str(status).strip().lower()=='target-only in sampled hog' else 'Unresolved references'
    tokens=[t.strip().lower() for t in str(ref).split(';') if t.strip()]; groups=set()
    for t in tokens:
        if t in {'fhepatica','clonorchis_sinensis','trichobilharzia_regenti'}: groups.add('P')
        elif t.startswith(('bench_caenorhabditis_elegans_','bench_drosophila_melanogaster_')):groups.add('E')
        elif t.startswith(tuple('bench_'+s+'_' for s in ('canis_familiaris','ciona_intestinalis','danio_rerio','gallus_gallus','homo_sapiens','monodelphis_domestica','mus_musculus','pan_troglodytes','rattus_norvegicus','tetraodon_nigroviridis'))):groups.add('D')
        else: return 'Unresolved references'
    if 'E' in groups and 'D' in groups:return 'Broad bilaterian'
    if groups=={'P'}:return 'Trematode references only'
    if groups:return 'Narrower metazoan'
    return 'Unresolved references'

def select(d,groups):
    mapping={o:k for k,ogs in groups.items() for o in ogs}
    if len(mapping)!=sum(map(len,groups.values())):raise ValueError('Duplicate OG in panel')
    missing=set(mapping)-set(d[OG])
    if missing: warnings.warn('Selected orthogroups not recovered: '+', '.join(sorted(missing)))
    q=d[d[OG].isin(mapping)].copy();q['comparison_set']=q[OG].map(mapping)
    return q

def aggregate(q,groups):
    rows=[]
    for (family,og,p),g in q.groupby(['comparison_set',OG,'profile'],sort=False):
        matched=g.topology_matched; sp=g.signalp_sp.eq(True).fillna(False); tm=g.tm_count
        r={'comparison_set':family,OG:og,'profile':p,'total':len(g),'assigned':int(g.assigned.sum()),'unassigned':int((~g.assigned).sum()),
           'ecm_tier_count':int(g.Adhesome_tier.eq('Adhesome-associated extracellular remodelers').sum()),
           'audited_families':'; '.join(sorted(g[FAM].dropna().unique())), 'protein_ids':'; '.join(sorted(g.protein_id)),
           'topology_matched':int(matched.sum()),'signalp_assessed':int(g.signalp_sp.notna().sum()),'signalp_SP':int(sp.sum()),
           'four_TM':int((matched & tm.eq(4)).sum()),'no_reported_TM':int((matched & tm.eq(0)).sum()),
           'SP_and_no_reported_TM':int((matched & sp & tm.eq(0)).sum())}
        for species,a in zip(SPECIES,ABBR):
            z=g[g.Specie.eq(species)];r[a]=len(z);r[a+'_assigned']=int(z.assigned.sum());r[a+'_unassigned']=int((~z.assigned).sum())
        rows.append(r)
    f=pd.DataFrame(rows);f['order']=f.comparison_set.map({k:i for i,k in enumerate(groups)})
    f=f.sort_values(['order',OG,'total','profile'],ascending=[True,True,False,True]).drop(columns='order').reset_index(drop=True)
    f.insert(0,'profile_id',[f'P{i+1:03}' for i in range(len(f))]);assert f.total.sum()==len(q) and (f.assigned+f.unassigned==f.total).all() and (f[ABBR].sum(axis=1)==f.total).all()
    return f

def blocks(profile):
    # Only adjacent exact repeats are collapsed in the drawing, not the CSV signature.
    return [(name,len(list(run))) for name,run in groupby(profile.split(' → '))]

def plot(f,stem,title,subtitle,out,dc,codes,topology):
    n=len(f); arch=[blocks(p) for p in f.profile]; maxd=max(map(len,arch))
    used=sorted({v for p in f.profile for v in p.split(' → ') if v!='UNRESOLVED'},key=lambda v:int(codes[v][1:]))
    fig=plt.figure(figsize=(22,15),facecolor='white');ax=fig.add_axes([.015,.08,.67,.82],projection='polar');ax.set_theta_zero_location('N');ax.set_theta_direction(-1);ax.set_axis_off()
    ng=f.comparison_set.nunique();gap=.043;step=(2*np.pi-ng*gap)/n; starts=[];cursor=gap/2
    for _,g in f.groupby('comparison_set',sort=False):
        for _ in range(len(g)):starts.append(cursor);cursor+=step
        cursor+=gap
    theta=np.array(starts)+step/2
    r0=1.18 if topology else 1.07;dr=min(.19,1.15/maxd);outer=r0+maxd*dr;ogr=outer+.16;famr=ogr+.14
    ax.set_ylim(0,famr+.32)
    def bar(t,b,h,c,w=None):ax.bar(t,h,width=step*.98 if w is None else max(w,.00001),bottom=b,color=c,edgecolor='white',linewidth=.25,align='center')
    count_colors=['#eef1f4','#bbd7e7','#72afd0','#377dad','#14466e'];family_colors=plt.get_cmap('Set2').colors
    frac_cmap=plt.get_cmap('Purples');is_tsp=stem.startswith('tetraspanin')
    def rot(t):
        d=np.degrees(t)%360;return -d+180 if 90<d<270 else -d
    for i,(t,row) in enumerate(zip(theta,f.itertuples())):
        for j,a in enumerate(ABBR):bar(t,.30+j*.09,.083,count_colors[min(int(getattr(row,a)),4)])
        frac=row.assigned/row.total;w=step*.98
        if frac:bar(t-w/2+w*frac/2,.95,.095,'#2166ac',w*frac)
        if frac<1:bar(t+w/2-w*(1-frac)/2,.95,.095,'#d38a47',w*(1-frac))
        if topology:
            k=row.four_TM if is_tsp else row.SP_and_no_reported_TM
            denom=row.topology_matched if is_tsp else row.signalp_assessed
            bar(t,1.055,.085,frac_cmap(.13+.83*k/denom) if denom else '#bdbdbd')
        for j,(v,repeats) in enumerate(arch[i]):
            bar(t,r0+j*dr,dr*.95,dc.get(v,'#b8bdc4'))
            label=codes.get(v,'?')+(f'×{repeats}' if repeats>1 else '')
            # Fit labels radially within the tile. Full repeated sequences remain in CSV.
            size=max(3.4,min(7.2,8.0 if n<60 else 6.0,dr*94, 12.0*dr/max(0.25,len(label)*.1)))
            ax.text(t,r0+(j+.47)*dr,label,ha='center',va='center',fontsize=size,rotation=rot(t),color='#17212b',bbox={'facecolor':'white','edgecolor':'none','alpha':.73,'pad':.05})
        ax.text(t,outer+.06,row.profile_id,fontsize=5.7 if n>65 else 7,ha='center',va='center',rotation=rot(t))
    labels=plot_labels(f.comparison_set)
    for j,(fam,g) in enumerate(f.groupby('comparison_set',sort=False)):
        idx=g.index.to_numpy();lo=starts[idx[0]];hi=starts[idx[-1]]+step;t=(lo+hi)/2
        bar(t,famr,.09,family_colors[j%len(family_colors)],hi-lo-.005)
        ax.text(t,famr+.16,labels[fam],fontsize=8 if n>65 else 9,fontweight='bold',ha='center',va='center',rotation=rot(t),rotation_mode='anchor')
    for (_,og),g in f.groupby(['comparison_set',OG],sort=False):
        idx=g.index.to_numpy();lo=starts[idx[0]];hi=starts[idx[-1]]+step;t=(lo+hi)/2
        bar(t,ogr,.085,'#505c6b',hi-lo-.003)
        ax.text(t,ogr+.043,og.replace('OG',''),ha='center',va='center',rotation=rot(t),fontsize=5.5 if n>65 else 6.7,color='white')
        ax.plot([lo,lo],[.29,famr+.09],color='#7d8793',lw=.4,alpha=.55)
    ax.text(0,0,'N → C\nDomain order\noutward',ha='center',va='center',fontsize=10,fontweight='bold')
    fig.text(.035,.967,title,fontsize=21,fontweight='bold',va='top');fig.text(.035,.934,f'{n} profiles · {f[OG].nunique()} orthogroups · {f.total.sum()} candidates | {subtitle}',fontsize=11,color='#45515e',va='top')
    x=.695;y=.865
    fig.text(x,y,'TRACKS · INSIDE → OUTSIDE',fontsize=11,fontweight='bold');y-=.026
    fig.text(x,y,'Sm · Sj · Sh · Sb · Sc · Si · Sr',fontsize=9.5);y-=.024
    for i,c in enumerate(count_colors):
        fig.add_artist(Rectangle((x+i*.047,y),.032,.014,transform=fig.transFigure,facecolor=c,edgecolor='#ccd0d4'));fig.text(x+i*.047+.016,y-.016,str(i) if i<4 else '≥4',ha='center',fontsize=8.5)
    y-=.045;fig.text(x,y,'Blue: assigned  |  Orange: unassigned',fontsize=9.4);y-=.025
    if topology:
        fig.text(x,y,'Topology track: '+('four predicted TM segments' if is_tsp else 'SignalP SP + no reported TM'),fontsize=9.1);y-=.024
        for i,v in enumerate([0,.25,.5,.75,1]):
            fig.add_artist(Rectangle((x+i*.047,y),.032,.012,transform=fig.transFigure,facecolor=frac_cmap(.13+.83*v),edgecolor='#ccd0d4'))
            fig.text(x+i*.047+.016,y-.014,str(round(v*100))+'%',ha='center',fontsize=8)
        y-=.043;fig.text(x,y,'Grey: no matched/assessed topology record',fontsize=8.8);y-=.024
    fig.text(x,y,'Domain code × n = n consecutive annotations',fontsize=9.2);y-=.024
    fig.text(x,y,'P = profile; grey ring = OG number',fontsize=9.2);y-=.025
    fig.text(x,y,'Outer sectors = '+('tetraspanin reference breadth' if is_tsp else 'curated comparison groups'),fontsize=9.2);y-=.04
    fig.text(x,y,'DOMAIN ANNOTATION KEY',fontsize=11,fontweight='bold');y-=.025
    cols=2 if len(used)>18 else 1;per=int(np.ceil(len(used)/cols));dy=min(.026,(y-.105)/max(per,1))
    for i,v in enumerate(used):
        col=i//per;j=i%per;xx=x+col*.148;yy=y-j*dy
        fig.add_artist(Rectangle((xx,yy-.003),.011,.012,transform=fig.transFigure,facecolor=dc[v],edgecolor='#68727d',lw=.35))
        label=codes[v]+'  '+v
        if cols==2 and len(label)>32:label=label[:29]+'…'
        fig.text(xx+.014,yy,label,fontsize=7.2 if cols==2 else 9)
    if any('UNRESOLVED' in p for p in f.profile):fig.text(x,.083,'?  Unresolved domain annotation',fontsize=8.5)
    fig.text(.035,.042,'Equal angular width per orthogroup-specific annotation profile. Domain tiles are ordered, not residue-scaled; repeated exact labels are compressed visually only.',fontsize=9,color='#45515e')
    fig.text(.035,.024,'Copy number refers to the curated repertoire. Domain annotations and topology are computational predictions; non-recovery is not proven loss. Full labels and counts: companion CSV.',fontsize=9,color='#45515e')
    if out is None:
        return fig
    fig.savefig(out/f'{stem}.png',dpi=600);fig.savefig(out/f'{stem}.svg');plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('workbook');p.add_argument('--sheet',default='Audited_family_assignment');p.add_argument('--topology',help='Optional Topology_predictions.xlsx');p.add_argument('--outdir',default='ecm_tetraspanin_circos_output');args=p.parse_args()
    out=Path(args.outdir);out.mkdir(parents=True,exist_ok=True)
    d=attach_topology(load(args.workbook,args.sheet),args.topology)
    tsp=d[d[FAM].str.contains(r'\btetraspanin\b',case=False,na=False)];tsp_ogs=set(tsp[OG]);tg={}
    for og,g in d[d[OG].isin(tsp_ogs)].groupby(OG):
        tax={tax_class(r,s) for r,s in zip(g.Orthology_reference_support,g.Orthology_HOG_status)}
        key=next(iter(tax)) if len(tax)==1 else 'Unresolved references'
        tg.setdefault(key,[]).append(og)
    tg={k:tg[k] for k in ('Broad bilaterian','Narrower metazoan','Trematode references only','Target-only HOG','Unresolved references') if k in tg}
    sets=[('ecm_scaffolds_circos','A | ECM-associated scaffold and ligand candidates','Matrix-associated families and extracellular ligand-like candidates',SCAFFOLDS),
          ('ecm_remodelers_circos','B | Extracellular remodelers and interface candidates','Proteases, matrix remodellers and additional extracellular / receptor-like candidates',REMODELERS),
          ('tetraspanin_circos','C | Tetraspanin membrane-interface repertoire','Family-associated profiles grouped by sampled reference breadth',tg)]
    panels=[];seen=set();summary=[];members=[]
    for stem,title,sub,groups in sets:
        q=select(d,groups)
        if q.empty: raise ValueError('No candidates in '+stem)
        if seen & set(q[OG]):raise ValueError('Overlapping panel OGs: '+str(seen&set(q[OG])))
        seen.update(q[OG]);f=aggregate(q,groups);panels.append((stem,title,sub,f));f.to_csv(out/f'{stem}_profiles.csv',index=False)
        cols=['protein_id','Specie',OG,FAM,'Adhesome_tier','comparison_set','profile','assigned','topology_matched','tm_count','signalp_sp']
        if args.topology:cols+=['DeepTMHMM_summary','SignalP_prediction','DeepLoc_Localizations']
        members.append(q[cols].assign(panel=stem).merge(f[['comparison_set',OG,'profile','profile_id']],on=['comparison_set',OG,'profile'],validate='many_to_one'))
    ecm_ogs=set(d.loc[d.Adhesome_tier.eq('Adhesome-associated extracellular remodelers'),OG]);missing=ecm_ogs-seen
    if missing:warnings.warn('ECM-tier orthogroups outside the curated panel sets: '+', '.join(sorted(missing)))
    domains=sorted({v for _,_,_,f in panels for p in f.profile for v in p.split(' → ') if v!='UNRESOLVED'})
    palette=list(plt.get_cmap('tab20').colors)+list(plt.get_cmap('tab20b').colors)+list(plt.get_cmap('tab20c').colors)
    dc={v:to_hex(palette[i%len(palette)]) for i,v in enumerate(domains)};codes={v:f'D{i+1:02}' for i,v in enumerate(domains)}
    pd.DataFrame({'domain_code':[codes[v] for v in domains],'annotation_label':domains,'colour':[dc[v] for v in domains]}).to_csv(out/'domain_dictionary.csv',index=False)
    pd.concat(members,ignore_index=True).to_csv(out/'candidate_membership_and_topology.csv',index=False)
    for stem,title,sub,f in panels:
        plot(f,stem,title,sub,out,dc,codes,bool(args.topology))
        for fam,g in f.groupby('comparison_set',sort=False):
            summary.append({'panel':stem,'comparison_set':fam,'orthogroups':g[OG].nunique(),'profiles':len(g),**{k:int(g[k].sum()) for k in ('total','assigned','unassigned','ecm_tier_count','topology_matched','signalp_assessed','signalp_SP','four_TM','no_reported_TM','SP_and_no_reported_TM')}})
        print(stem, 'profiles',len(f),'orthogroups',f[OG].nunique(),'candidates',f.total.sum(),'assigned',f.assigned.sum(),'unassigned',f.unassigned.sum(),'SP+no reported TM',f.SP_and_no_reported_TM.sum(),'4TM',f.four_TM.sum(),flush=True)
    pd.DataFrame(summary).to_csv(out/'comparison_summary.csv',index=False)
    print('Unique orthogroups:',len(seen),'Domain labels:',len(domains),'ECM tier OGs not selected:',len(missing),flush=True)

if __name__=='__main__':main()
