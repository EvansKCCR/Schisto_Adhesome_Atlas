#!/usr/bin/env python3
"""Comparative domain-profile Circos plots for selected adhesion scaffolds, actin regulators,
regulatory adaptors and membrane trafficking machinery. No changes to the input workbook.
Usage: python plot_expanded_architecture_circos.py adhesome_candidates_list.xlsx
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
    fig=plt.figure(figsize=(21,14),facecolor='white'); ax=fig.add_axes([.015,.09,.65,.80],projection='polar'); ax.set_theta_zero_location('N');ax.set_theta_direction(-1);ax.set_axis_off()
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
            ax.text(t,r0+(j+.46)*dr,codes.get(v,'?'),ha='center',va='center',fontsize=4.6 if maxd>18 else 5.4 if n>45 else 6.3,rotation=rot(t),color='#17212b',bbox={'facecolor':'white','edgecolor':'none','alpha':.74,'pad':.15})
        ax.text(t,outer+.06,row.profile_id,fontsize=6 if n>45 else 7,ha='center',va='center',rotation=rot(t))
    labels=plot_labels(f.comparison_set)
    for j,(fam,g) in enumerate(f.groupby('comparison_set',sort=False)):
        idx=g.index.to_numpy();lo=starts[idx[0]];hi=starts[idx[-1]]+step;t=(lo+hi)/2
        bar(t,famr,.09,family_colors[j%len(family_colors)],hi-lo-.004)
        ax.text(t,famr+.14,labels[fam],fontsize=6.5 if n>65 else 7.5 if n>45 else 8.4,fontweight='bold',ha='center',va='center',rotation=rot(t),rotation_mode='anchor')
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
    fig.savefig(out/f'{stem}.png',dpi=220);fig.savefig(out/f'{stem}.svg');plt.close(fig)


# Selected biological comparison groups, not assertions of orthology or activity.
STRUCTURAL={
 'Integrin α':['OG0000422','OG0001172'], 'Integrin β':['OG0000266'],
 'Talin':['OG0001393'], 'Kindlin':['OG0000774'], 'Vinculin':['OG0001659','OG0003754'],
 'PINCH':['OG0001569','OG0008613'], 'Parvin':['OG0000655','OG0006788'],
 'Paxillin / PDZ':['OG0000097'], 'Tensin':['OG0000356','OG0007042','OG0003811'],
 'CAS':['OG0006292'], 'Ajuba':['OG0000199'], 'Testin':['OG0000337'], 'LASP':['OG0002726'],
 'Palladin / myotilin':['OG0001919','OG0006639','OG0009172'], 'ERM / NF2':['OG0000335']}
ACTIN={
 'Actin':['OG0003406','OG0003882','OG0004862','OG0005518'],
 'ADF / cofilin':['OG0000578','OG0012338'], 'Profilin':['OG0006858'],
 'Ena/VASP':['OG0000727'], 'Cortactin / ADF-H–SH3':['OG0002310','OG0003713'],
 'WASP / ABI':['OG0001675','OG0001574'], 'Arp2/3 components':['OG0003535','OG0002111','OG0002184'],
 'GMF / coronin':['OG0001483','OG0000333'], 'Gelsolin / CapG':['OG0000245','OG0002623'],
 'Twinfilin':['OG0002011'], 'EPS8':['OG0000366'], 'Plastin':['OG0000776'],
 'Alpha-actinin':['OG0000533'], 'Filamin':['OG0000775'], 'abLIM':['OG0000651'],
 'Supervillin':['OG0002836'], 'Myosin II':['OG0000785','OG0006868','OG0004277'], 'Unconventional myosin':['OG0002199']}
REGULATORY={
 'PI3K catalytic':['OG0000616','OG0001428'], 'PI3K p85-like':['OG0001019'],
 'PTEN':['OG0001658'], 'mTOR':['OG0003414'], 'Raptor':['OG0004196'],
 'RIAM-like':['OG0001190'], 'Rap1 / Rap2':['OG0001270','OG0001214'],
 'Ras':['OG0000571','OG0002693'], 'Grb2':['OG0001169','OG0002934'],
 'Shc':['OG0000981'], 'Nck':['OG0001895'], 'SRCIN1':['OG0001674'], 'CBL':['OG0001447'],
 'SHP / PTPN':['OG0001377','OG0001411','OG0012918','OG0001898'],
 'PP2A / PP4 / PP6':['OG0002053','OG0004295','OG0004296','OG0007797'],
 'Calcineurin / PP5':['OG0000609','OG0002049'], 'PPKL / PP1':['OG0000544','OG0007305'],
 'PIP kinase':['OG0000769','OG0001017'], 'PLC':['OG0002147','OG0000647'],
 'Calpain':['OG0000191','OG0000208','OG0002529','OG0005430']}
TRAFFICKING={
 'Rab1/2':['OG0002539','OG0004310','OG0007314'], 'Rab3/27/39':['OG0000587','OG0007440','OG0002020','OG0001179'],
 'Rab4/5/14':['OG0000513','OG0001416'], 'Rab6/7':['OG0001082','OG0001114'],
 'Rab8/10/13/18':['OG0002041','OG0004858','OG0003420'], 'Rab11':['OG0000424'],
 'Other Rab-like':['OG0017339','OG0017439','OG0002349','OG0003615','OG0007016','OG0007313','OG0000742'],
 'EHD':['OG0000625'], 'Dynamin':['OG0000688','OG0002487'],
 'Sorting nexins':['OG0002009','OG0002987','OG0001454','OG0001232'],
 'GIPC / STAM':['OG0001666','OG0002320','OG0003356'], 'HRS / EEA1':['OG0005689','OG0003840'],
 'BAR adaptors':['OG0000684','OG0000458','OG0001121','OG0004763'],
 'RIM':['OG0000601']}

def main():
    p=argparse.ArgumentParser();p.add_argument('workbook');p.add_argument('--outdir',default='expanded_architecture_circos_output');args=p.parse_args();out=Path(args.outdir);out.mkdir(parents=True,exist_ok=True)
    d=load(args.workbook)
    old={o for m in (KINASES,RHO_CORE,regulator_groups(d,'GEF'),regulator_groups(d,'GAP')) for ogs in m.values() for o in ogs}
    # Remove all orthogroups plotted in the earlier kinase/Rho sets (including RAF and ERK).
    # Lipid kinases and mTOR are explicitly retained if not in those sets.
    sets=[('structural_circos','Receptor and structural adhesion machinery','Selected structural scaffolds; FAK retained only in the earlier kinase panel',STRUCTURAL),
          ('actin_circos','Actin-regulatory compartment','Actin assembly, turnover, organisation and contractile machinery',ACTIN),
          ('regulatory_circos','Regulatory and signalling adaptor machinery','Selected PI3K, mTOR, phosphatase and adaptor groups',REGULATORY),
          ('trafficking_circos','Rab- and EHD-associated trafficking machinery','Selected small GTPases, membrane remodellers and trafficking adaptors',TRAFFICKING)]
    panels=[];seen=set();audit=[]
    for stem,title,sub,groups in sets:
        filtered={k:[o for o in ogs if o not in old] for k,ogs in groups.items()};filtered={k:v for k,v in filtered.items() if v}
        for k,ogs in groups.items():
            for o in ogs:
                if o in old:audit.append({'panel':stem,'comparison_set':k,OG:o,'decision':'excluded_previous_kinase_Rho_panel'})
        q=select(d,filtered)
        excl=q.Adhesome_tier.eq('Adhesome-associated extracellular remodelers')
        if excl.any():print('Excluded ECM-tier candidates:',q.loc[excl,'protein_id'].tolist())
        q=q[~excl].copy()
        if seen & set(q[OG]):raise ValueError('New panels overlap: '+str(seen & set(q[OG])))
        seen.update(q[OG]);f=aggregate(q,filtered);panels.append((stem,title,sub,f));f.to_csv(out/f'{stem}_profiles.csv',index=False)
    domains=sorted({v for _,_,_,f in panels for p in f.profile for v in p.split(' → ') if v!='UNRESOLVED'})
    palette=list(plt.get_cmap('tab20').colors)+list(plt.get_cmap('tab20b').colors)+list(plt.get_cmap('tab20c').colors)
    dc={v:to_hex(palette[i%len(palette)]) for i,v in enumerate(domains)};codes={v:f'D{i+1:02}' for i,v in enumerate(domains)}
    pd.DataFrame({'domain_code':[codes[v] for v in domains],'annotation_label':domains,'colour':[dc[v] for v in domains]}).to_csv(out/'domain_dictionary.csv',index=False)
    summary=[]
    for stem,title,sub,f in panels:
        plot(f,stem,title,sub,out,dc,codes)
        for fam,g in f.groupby('comparison_set',sort=False):summary.append({'panel':stem,'comparison_set':fam,'orthogroups':g[OG].nunique(),'profiles':len(g),'candidates':g.total.sum(),'assigned':g.assigned.sum(),'unassigned':g.unassigned.sum()})
        print(stem,len(f),f[OG].nunique(),f.total.sum(),f.assigned.sum(),f.unassigned.sum(),flush=True)
    pd.DataFrame(summary).to_csv(out/'comparison_summary.csv',index=False)
    print('Unique orthogroups',len(seen),'prior overlap',len(seen&old),'domain annotations',len(domains))
if __name__=='__main__':main()
