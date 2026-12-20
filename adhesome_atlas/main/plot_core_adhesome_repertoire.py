#!/usr/bin/env python3
"""Plot a species-group-aligned adhesion-family repertoire from the audited workbook.
Usage: python plot_core_adhesome_repertoire.py adhesome_candidates_list.xlsx
Dependencies: openpyxl, matplotlib, numpy. No workbook changes.
Species-group context: Lawton et al. 2011, doi:10.1186/1756-3305-4-131.
"""
import argparse, csv, re
from pathlib import Path
from collections import Counter
import openpyxl
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch, Patch, Circle
from matplotlib.lines import Line2D
import numpy as np

SPECIES=['Schistosoma japonicum','Schistosoma mansoni','Schistosoma rodhaini','Schistosoma haematobium','Schistosoma intercalatum','Schistosoma bovis','Schistosoma curassoni']
GROUPS=[('japonicum',0,0,'#8363a6'),('mansoni',1,2,'#268879'),('haematobium',3,6,'#b67536')]
FAMILIES=['Integrin α','Integrin β','Kindlin','Talin','Vinculin','ILK','PINCH','Parvin','Paxillin','FAK','Src','α-Actinin','Actin']
PRIMARY={'Integrin alpha':'Integrin α','Integrin beta':'Integrin β','Kindlin-family integrin-associated adaptor':'Kindlin','Talin':'Talin','Vinculin':'Vinculin','Integrin-linked kinase, ILK, pseudokinase family':'ILK','PINCH':'PINCH','PINCH-family five-LIM focal-adhesion adaptor':'PINCH','Parvin family':'Parvin','Leupaxin/paxillin-like four-LIM focal-adhesion scaffold':'Paxillin','FAK/PTK2-family focal-adhesion tyrosine kinase':'FAK','Src-family non-receptor tyrosine kinase':'Src','Alpha-actinin family':'α-Actinin','Actin (conventional)':'Actin'}
ALT={'Integrin alpha-like segment (Ig3)':'Integrin α','Incomplete kindlin-family candidate':'Kindlin','FERM–PH protein, possible incomplete kindlin':'Kindlin','Incomplete parvin-family candidate':'Parvin','Parvin-related protein with N-terminal ClpP-like region':'Parvin','Incomplete FAK/PTK2-family focal-adhesion tyrosine kinase':'FAK','Src-family kinase regulatory-region fragment':'Src'}
BLUE='#23558a'; LIGHT='#83c5db'; BG='#f0f2f4'; INK='#22303d'; ORANGE='#b67536'; GREEN='#268879'

def classify(row):
    f=row['putative_audited_family']; arch=str(row['Consolidated_architecture'] or '')
    # Audit-label exception: nine PDZ-only entries do not support a four-LIM Paxillin architecture.
    domains=[re.sub(r'\s*\(\d+\s*[-–]\s*\d+\)\s*','',x).strip().casefold() for x in arch.split('->')]
    if f in ALT: return ALT[f],'alternative','Explicit incomplete, fragment, or related family label'
    if f not in PRIMARY: return None,None,None
    family=PRIMARY[f]
    if family=='Paxillin' and domains.count('lim')!=4:
        return family,'excluded','No four-LIM annotation; PDZ-only records not counted as Paxillin'
    if family=='Parvin' and any('clpp' in x for x in domains):
        return family,'alternative','ClpP-like region in recovered annotation; divergent candidate'
    return family,'primary','Audited family label; not a claim of complete canonical architecture'

def read_rows(path):
    w=openpyxl.load_workbook(path,read_only=True,data_only=True)
    try:
        it=w['Audited_family_assignment'].values; headers=next(it)
        required={'Specie','protein_id','putative_audited_family','Orthology_Orthogroup','Consolidated_architecture','Adhesome_tier','missing_domain'}
        if not required.issubset(headers): raise ValueError(f'Missing required columns: {required-set(headers)}')
        return classify_rows(dict(zip(headers,v)) for v in it)
    finally:
        w.close()

def classify_rows(records):
    seen=set(); out=[]
    for r in records:
        pid=r['protein_id']; sp=r['Specie']
        if pid in seen: raise ValueError(f'Duplicate protein identifier: {pid}')
        seen.add(pid)
        if sp not in SPECIES: raise ValueError(f'Unexpected species {sp}')
        family,status,reason=classify(r)
        if family: out.append(dict(species=sp,protein_id=pid,orthogroup=r['Orthology_Orthogroup'],comparison_family=family,status=status,reason=reason,audited_family=r['putative_audited_family'],architecture=r['Consolidated_architecture'],missing_domain=r['missing_domain'],adhesome_tier=r['Adhesome_tier']))
    return out

def save_csv(path,rows):
    with open(path,'w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)

def plot(rows,out=None):
    count=Counter((r['species'],r['comparison_family'],r['status']) for r in rows)
    tab=[dict(species=s,family=f,primary=count[s,f,'primary'],alternative=count[s,f,'alternative'],excluded=count[s,f,'excluded']) for s in SPECIES for f in FAMILIES]
    if out is not None:
        save_csv(out/'repertoire_counts.csv',tab); save_csv(out/'candidate_membership.csv',rows)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none','pdf.fonttype':42})
    fig=plt.figure(figsize=(17,8.3),facecolor='white')
    ax=fig.add_axes([.247,.31,.47,.48]); tree=fig.add_axes([.025,.31,.205,.48]); sc=fig.add_axes([.745,.19,.24,.64]);
    fig.text(.025,.96,'Comparative repertoire of the integrin-associated adhesion machinery',fontsize=20,weight='bold',color=INK)
    fig.text(.025,.915,'Seven Schistosoma species  |  Audited family assignments and annotation variants',fontsize=12,color='#536574')
    fig.text(.025,.855,'A',fontsize=17,weight='bold'); fig.text(.049,.855,'Species-group context',fontsize=13,weight='bold')
    fig.text(.247,.855,'B',fontsize=17,weight='bold'); fig.text(.273,.855,'Candidate repertoire',fontsize=13,weight='bold')
    fig.text(.745,.855,'C',fontsize=17,weight='bold'); fig.text(.77,.855,'Conceptual adhesion complex',fontsize=13,weight='bold')
    # Taxonomic scaffold: resolved between groups, unresolved inside haematobium group.
    tree.set_xlim(0,4.5); tree.set_ylim(6.5,-.5); tree.axis('off')
    # root at midpoint between japonicum and other groups; groups split below
    tree.plot([.2,.2],[0,3.5],c=INK,lw=1.5); tree.plot([.2,1.5],[0,0],c=GROUPS[0][3],lw=2)
    tree.plot([.2,.65],[3.5,3.5],c=INK,lw=1.5); tree.plot([.65,.65],[1.5,4.5],c=INK,lw=1.5)
    for g,lo,hi,col in GROUPS[1:]:
        mid=(lo+hi)/2; tree.plot([.65,1.13],[mid,mid],c=INK,lw=1.5); tree.plot([1.13,1.13],[lo,hi],c=col,lw=2)
        for y in range(lo,hi+1): tree.plot([1.13,1.5],[y,y],c=col,lw=2)
    for i,s in enumerate(SPECIES):
        col=next(g[3] for g in GROUPS if g[1]<=i<=g[2]); tree.text(1.62,i,s.replace('Schistosoma ','S. '),va='center',fontstyle='italic',fontsize=11,color=col)
    # heatmap: one tile per species-family; dual counts for primary and alternative.
    ax.set_xlim(-.5,len(FAMILIES)-.5); ax.set_ylim(6.5,-.5); ax.set_aspect('auto');
    for i,s in enumerate(SPECIES):
        for j,f in enumerate(FAMILIES):
            p,a=count[s,f,'primary'],count[s,f,'alternative']; color=BLUE if p else LIGHT if a else BG
            ax.add_patch(Rectangle((j-.48,i-.48),.96,.96,facecolor=color,edgecolor='white',lw=.8))
            if p and a:
                ax.add_patch(Rectangle((j+.25,i-.48),.23,.96,facecolor=LIGHT,edgecolor='none'))
            label=f'{p}+{a}' if p and a else str(p or a) if p or a else '–'
            ax.text(j-.04 if p and a else j,i,label,ha='center',va='center',fontsize=10,color='white' if p else INK,weight='bold' if p or a else 'normal')
    ax.set_xticks(range(len(FAMILIES)),FAMILIES,rotation=55,ha='right',rotation_mode='anchor'); ax.tick_params(axis='both',length=0,pad=6); ax.set_yticks([])
    for sp in ax.spines.values():sp.set_visible(False)
    for y in [.5,2.5]:
        ax.axhline(y,color='white',lw=3)
    # schematic: conceptual, not direct binding map. Use group boxes and arrows as functional links.
    sc.set_xlim(0,10); sc.set_ylim(0,12); sc.axis('off')
    def box(x,y,w,h,t,fc,ec=INK,fs=10):
        sc.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.06,rounding_size=.18',facecolor=fc,edgecolor=ec,lw=1.2)); sc.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=fs,color=INK)
    def link(x,y,X,Y,c=INK,ls='-'):
        sc.annotate('',xy=(X,Y),xytext=(x,y),arrowprops=dict(arrowstyle='-|>',lw=1.25,color=c,linestyle=ls,shrinkA=2,shrinkB=2))
    box(2.4,10.45,5.2,.8,'Extracellular ligand context','#f4e8d8',ORANGE)
    sc.add_patch(Rectangle((.1,8.45),9.8,.28,facecolor='#d6dee5',edgecolor='none')); sc.text(9.9,8.85,'Membrane',ha='right',fontsize=8,color='#536574')
    box(3.35,8.35,1.45,1.55,'α','#f3c981',ORANGE,14); box(4.95,8.15,1.45,1.75,'β','#f3c981',ORANGE,14); link(5,10.45,5,9.95,ORANGE)
    box(.25,6.85,2.25,.8,'Talin','#dce9f6',BLUE); box(3.0,6.85,2.5,.8,'Kindlin','#dceee9',GREEN); box(6.5,6.85,3.15,.8,'FAK / Src','#ece8f3','#8363a6')
    link(5.5,8.1,1.4,7.65,BLUE); link(5.5,8.1,4.25,7.65,GREEN); link(5.8,8.1,8,7.65,'#8363a6',':')
    box(.25,5.45,2.25,.8,'Vinculin','#dce9f6',BLUE); link(1.38,6.85,1.38,6.25,BLUE)
    box(3.0,5.45,2.5,.8,'ILK','#dceee9',GREEN); link(4.25,6.85,4.25,6.25,GREEN)
    box(2.65,4.05,1.8,.8,'PINCH','#dceee9',GREEN); box(4.7,4.05,1.8,.8,'Parvin','#dceee9',GREEN); link(4.25,5.45,3.55,4.85,GREEN); link(4.25,5.45,5.6,4.85,GREEN)
    box(7.0,5.45,2.65,.8,'Paxillin','#ece8f3','#8363a6'); link(8,6.85,8.3,6.25,'#8363a6',':')
    for i in range(20): sc.add_patch(Circle((.45+i*.48,2.78+(i%2)*.23),.28,fc='#d9dee4',ec='#657788',lw=.8))
    sc.text(5,2.25,'F-actin',ha='center',fontsize=11,weight='bold'); link(1.38,5.45,1.38,3.12,BLUE); link(5.6,4.05,5.6,3.12,GREEN)
    box(2.2,.9,5.6,.75,'α-Actinin / actin organisation','#f0f2f4','#657788'); link(5,2.12,5,1.65,'#657788')
    sc.text(5,.2,'Functional schematic; not a validated\nSchistosoma interaction map',ha='center',va='center',fontsize=9,color='#536574')
    # legend and notes
    handles=[Patch(fc=BLUE,label='Audited family candidate'),Patch(fc=LIGHT,label='Incomplete / related / divergent candidate'),Patch(fc=BG,label='No candidate recovered in these categories')]
    fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(.24,.12),ncol=1,frameon=False,fontsize=10)
    fig.text(.025,.245,'Species groups follow Lawton et al. (2011).\nWithin-group branches unresolved; no branch lengths\nor ancestral gain/loss inferred.',fontsize=9,color='#536574',va='top')
    fig.text(.247,.083,'Numbers = candidate counts; p+a = primary + alternative. A family label does not establish a complete architecture.',fontsize=10,color=INK)
    fig.text(.247,.048,'Paxillin: PDZ-only annotations excluded and retained in the membership CSV. Source: Audited_family_assignment.',fontsize=9,color='#536574')
    if out is None:
        return fig
    for ext in ('png','svg'):
        fig.savefig(out/f'core_adhesome_repertoire.{ext}',dpi=300,facecolor='white')
    fig.savefig(out/'preview.png',dpi=110,facecolor='white'); plt.close(fig)
    print('Total included:',sum(r['status']!='excluded' for r in rows),'Excluded:',sum(r['status']=='excluded' for r in rows))
    for f in FAMILIES: print(f, sum(count[s,f,'primary'] for s in SPECIES),sum(count[s,f,'alternative'] for s in SPECIES),sum(count[s,f,'excluded'] for s in SPECIES))

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('workbook',type=Path); p.add_argument('--outdir',type=Path,default=Path('core_adhesome_repertoire_output')); a=p.parse_args(); a.outdir.mkdir(parents=True,exist_ok=True); plot(read_rows(a.workbook),a.outdir)
if __name__=='__main__': main()
