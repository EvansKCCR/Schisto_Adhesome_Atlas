"""Source-driven research entry point; never changes candidate scores or assignments."""
from functools import partial
from html import escape
from pathlib import Path
import re
from urllib.parse import urlencode, urlsplit, urlunsplit

from candidate_profiles import atlas_url


OVERVIEW = ('The Schisto-Adhesome Atlas provides a comparative framework for identifying and '
    'prioritizing adhesion-associated proteins across medically important Schistosoma species. '
    'Candidate prioritization integrates protein-family evidence, orthology, predicted biological '
    'function, host similarity, and published experimental findings to identify promising targets '
    'for further investigation.')

# The brief names research themes and accessions. The catalogue supplies live values.
FEATURES = [
    dict(key='tetraspanins', families=('tetraspanin_like',), label='Tetraspanin-like proteins',
         objective='Comparative vaccine-antigen discovery',
         next='Extracellular-loop architecture, EC2 conservation, and tegument accessibility.'),
    dict(key='calpains', families=('calpain_like',), label='Calpain-like cysteine proteases',
         objective='Vaccine-antigen evaluation and comparative protease characterization',
         next='Expression conservation, biochemical characterization, and host–parasite selectivity.'),
    dict(key='integrins', families=('integrin_alpha', 'integrin_beta'), label='Integrin α/β receptors',
         objective='Receptor function, reproduction, and adhesion signaling',
         next='Receptor pairing, domain architecture, ligand recognition, and functional validation.'),
]
FAMILY_JOINS = {
    'Src-family kinases': ('Src',), 'FAK': ('FAK',), 'ILK': ('ILK',),
    'Kindlin': ('kindlin',), 'Talin': ('talin',), 'Vinculin': ('vinculin',),
    'Collagen-like ECM proteins': ('Collagen-like extracellular-matrix protein, subtype unresolved',
        'Laminin-G-containing collagen-like extracellular-matrix protein',
        'Type IV collagen-like basement-membrane protein',
        'VWC-domain-containing collagen-like extracellular-matrix protein'),
    'Laminin-chain proteins': ('Laminin α chain', 'Laminin β chain', 'Laminin-chain protein'),
    'Netrin-like laminin-domain proteins': ('Netrin-like laminin-domain protein',),
    'PINCH-like adaptors':('PINCH_like',),'Parvin-like actin adaptors':('Parvin_like',),
    'Paxillin-like adaptors':('paxillin_like',),'Nck adaptors':('Nck',),
    'PAK-like kinases':('PAK_like',),'Rho GTPase-like proteins':('Rho_GTPase_like',),
    'PKC-like kinases':('PKC_like',),'Alpha-actinin and filamin':('alpha_actinin','filamin'),
    'ARPC2-like actin nucleation components':('ARPC2_like',),'PIP5K-like lipid kinases':('PIP5K_like',),
    'ADAM-like membrane metalloproteases':('ADAM_like',),'KCNH-like potassium channels':('KCNH_like',),
    'MAPK-like kinases':('MAPK-like',),
    'Mixed-lineage MAP3Ks':('Mixed-lineage kinase family, MLK-like MAP3K',),
    'Fatty-acid-binding proteins':('Fatty-acid-binding protein (FABP)-like',),
}
# Explicit display joins for the two catalogue naming versions. No source family
# assignments are renamed, inferred or combined with a different biological family.
FAMILY_ALIASES = {
    'tetraspanin_like': ('tetraspanin_like','tetraspanin-like'),
    'calpain_like': ('calpain_like','calpain-like','C2-domain-containing noncanonical calpain',
        'MIT-domain-containing noncanonical calpain family','Calpain family (Peptidase C2)'),
    'integrin_alpha': ('integrin_alpha','integrin alpha'),
    'integrin_beta': ('integrin_beta','integrin beta'),
    'collagen_like': ('collagen_like','collagen-like'),
    'laminin_like': ('laminin_like','laminin-like'),
    'PKC_like': ('PKC_like','Novel protein kinase C family, PKCε-like'),
    'ARPC2_like': ('ARPC2_like','ARPC2'),
    'PIP5K_like': ('PIP5K_like','Type-I/II phosphatidylinositol-phosphate kinase family'),
    'MAPK-like': ('MAPK-like','JNK MAP kinase family'),
    'Fatty-acid-binding protein (FABP)-like': ('Fatty-acid-binding protein (FABP)-like','FABP'),
    'KCNH_like': ('KCNH_like','KCNH/ether-a-go-go-family potassium channel',
        'KCNH-family voltage-gated potassium channel, compact subtype',
        'KCNH-family voltage-gated potassium channel, expanded-core subtype',
        'KCNH-family voltage-gated potassium channel, long-linker subtype',
        'KCNH-family voltage-gated potassium channel, long-tail subtype',
        'KCNH-family voltage-gated potassium channel, mid-position channel subtype',
        'KCNH-family voltage-gated potassium channel, incomplete',
        'KCNH-family voltage-gated potassium channel, PAS-deficient',
        'KCNH-family voltage-gated potassium channel, truncated',
        'KCNH-family voltage-gated potassium channel fragment',
        'KCNH-family potassium channel–calpain fusion protein'),
}
TABLE_HEADERS={
    'Candidate or orthogroup':('Candidate or orthogroup','Development objective','First decisive experiment or analysis'),
    'Protein ID':('Protein ID','Assignment','Main justification'),
    'Candidate family':('Candidate family','Supported proteins','Representative S. mansoni IDs','Priority and rationale'),
    'Evaluation criterion':('Evaluation criterion','Vaccine/antibody candidate','Small-molecule drug candidate'),
}
REFERENCE_HOST=r'(?:doi\.org|(?:pubmed|pmc)\.ncbi\.nlm\.nih\.gov)'
CITATION_PATTERN=rf'\[([^\]\n]+)\]\((https://{REFERENCE_HOST}/[^\s)]+)\)|\(([^()\n]+)\)\[(https://{REFERENCE_HOST}/[^\]\s]+)\]'
PROTEIN_PATTERN=r'(?:[A-Za-z]+__)?(?:Smp_|MS3_|EWB00_|SBOV2_|SCUR1_|SINT2_|SRDH2_)\d+(?:\.\d+)?'
ORTHOGROUP_LINK=re.compile(r'\[(?P<group_label>[^\]\n]+)\]\('
    rf'(?:https://schistoadhesomeatlas\.streamlit\.app/)?\?view=Orthology&'
    rf'(?:orthogroup=(?P<group_id>OG\d{{7}})|protein=(?P<group_protein>{PROTEIN_PATTERN}))\)')
ROADMAP_OBJECTIVE_END=r'\b(?:discovery|target|mechanism|characterization|validation|investigation|evaluation)'

PROGRAMMES = (
    ('Tegument-associated antigen discovery', 'Sm-TSP-2, divergent tetraspanins, Sm-p80 and SmCalp2',
        'Established experimental and translational foundation'),
    ('Integrin-associated reproductive signalling', 'Integrin β, divergent integrin α, ILK, PINCH, Nck2, SmTK4 and VKR1',
        'Parasite-specific functional evidence'),
    ('Flatworm-associated actin regulation', 'Actin, ADF/Cofilin, Profilin and Ena/VASP',
        'Distinctive comparative finding'),
    ('Alternative adhesion scaffolds', 'LIM-less ZASP, Parvin, Tensin, Cortactin-like scaffolds and incomplete FAK',
        'Exploratory molecular-interface discovery'),
    ('Divergent intracellular signalling', 'C1-containing PIK3R-like and AKT–PICOT-like candidates',
        'Exploratory regulatory architecture discovery'),
)
PROGRAMME_SECTIONS = (
    'Host–parasite interface and antigen discovery',
    'Integrin-associated reproduction and developmental regulation',
    'Potentially parasite-adapted cytoskeletal machinery',
    'Complementary regulatory and translational candidates',
    'Target prioritisation and validation',
)


def load_programme_brief(text):
    """Map the revised research brief to the five Introduction programmes."""
    sections = list(re.finditer(r'^##[ \t]+(?:\d+[.)][ \t]+)?(.+?)[ \t]*$', text, re.M))
    by_title = {
        heading[1].casefold(): text[heading.end():end].strip()
        for heading, end in zip(sections, [heading.start() for heading in sections[1:]] + [len(text)])
    }
    if not all(title.casefold() in by_title for title in PROGRAMME_SECTIONS):
        return None
    antigen, reproduction, cytoskeleton, signalling, validation = (
        by_title[title.casefold()] for title in PROGRAMME_SECTIONS
    )
    actin, heading, scaffolds = cytoskeleton.partition('### Divergent adhesion-associated scaffolds and regulatory interfaces')
    if not heading or not all((antigen, reproduction, actin.strip(), scaffolds.strip(), signalling, validation)):
        return None
    # Keep the representative accessions and research questions together when
    # the overview separates the two topics discussed in the source section.
    moved_rows = []
    actin_lines = []
    for line in actin.splitlines():
        if re.match(r'^\|\s*(?:Cortactin-like scaffolds|LIM-less ZASP)\s+—', line):
            moved_rows.append(line)
        else:
            actin_lines.append(line)
    scaffold_overview = ''
    if moved_rows:
        scaffold_overview = ('| Molecular group | Representative candidates | Research objective |\n'
            '|---|---|---|\n' + '\n'.join(moved_rows) + '\n\n')
    overview = re.sub(r'^#\s+[^\n]+\n', '', text[:sections[0].start()], count=1).strip()
    return {
        'overview': overview,
        'programmes': [dict(title=title, focus=focus, evidence=evidence, text=body.strip())
            for (title, focus, evidence), body in zip(PROGRAMMES,
                (antigen, reproduction, '\n'.join(actin_lines), scaffold_overview + scaffolds.strip(), signalling))],
        'validation': validation,
    }


def _plain_cells(line,first_header):
    """Recognize explicit ID/classification and prose boundaries in plain-text tables.

    Ambiguous rows fail rather than silently shifting scientific content between
    columns. Tabs and Markdown pipes support arbitrary prose without these rules.
    """
    patterns={
        'Candidate or orthogroup':rf'^((?:OG\d+(?:/OG\d+)*\s+\S+)|(?:.+?\([^)]*(?:Smp_|OG)\d+[^)]*\))|(?:.+?\brepresentatives))\s+(.+?{ROADMAP_OBJECTIVE_END})\s+(.+)$',
        'Protein ID':r'^(\S+)\s+((?:Supported|Provisional|Unassigned|Unresolved)\s+integrin\s+(?:alpha|beta|α|β)(?:\s+hypothesis)?)\s+(.+)$',
        'Candidate family':r'^(.+?)\s+(\d+.*?)\s+(Smp_\d+(?:\s*,\s*Smp_\d+)*)\s+(.+)$',
    }
    if first_header=='Evaluation criterion':
        starts=list(re.finditer(r'(?<!\S)[A-Z][a-z]{2,}[\w/-]*',line))
        if len(starts)==3 and starts[0].start()==0:
            return [line[starts[i].start():starts[i+1].start()].strip() for i in range(2)]+[line[starts[2].start():]]
    else:
        match=re.fullmatch(patterns[first_header],line,re.I)
        if match:return list(match.groups())
    raise ValueError('Ambiguous '+first_header+' table row; use tabs or Markdown pipes: '+line)


def _table_block(text, first_header):
    """Read tab, Markdown-pipe and recognizable space-separated source tables."""
    lines=text.splitlines();headers=TABLE_HEADERS[first_header]
    normalized=lambda value:' '.join(value.replace('|',' ').split())
    start=next((i for i,line in enumerate(lines) if normalized(line)==normalized(' '.join(headers))),None)
    if start is None:raise ValueError('Missing research-priority table: '+first_header)
    rows=[];end=start+1
    for index in range(start+1,len(lines)):
        line=lines[index].strip()
        if not line:break
        end=index+1
        if re.fullmatch(r'[|:\-\s]+',line):continue
        if '\t' in line:
            values=[v.strip() for v in line.split('\t')]
            if first_header=='Candidate or orthogroup' and len(values)==2:
                # A mixed-delimiter row can retain an explicit candidate cell.
                # Split the remaining prose only at a unique objective boundary.
                remainder=values[1]
                boundaries=list(re.finditer(ROADMAP_OBJECTIVE_END+r'\s+(?=[A-Z])',remainder))
                if len(boundaries)==1:
                    boundary=boundaries[0]
                    values[1:]=[remainder[:boundary.end()].rstrip(),remainder[boundary.end():]]
        elif line.startswith('|') and line.endswith('|'):values=[v.strip() for v in line[1:-1].split('|')]
        else:
            values=re.split(r'\s{2,}',line)
            if len(values)!=len(headers):values=_plain_cells(' '.join(line.split()),first_header)
        if len(values)!=len(headers) or any(not value for value in values):
            raise ValueError('Incomplete research-priority table row: '+line)
        rows.append(dict(zip(headers,values)))
    if not rows:raise ValueError('Empty research-priority table: '+first_header)
    return rows,start,end


def _tabular(text,first_header):
    return _table_block(text,first_header)[0]


def _number(value):
    if value.isdigit():return int(value)
    words='zero one two three four five six seven eight nine ten eleven twelve thirteen fourteen fifteen sixteen seventeen eighteen nineteen twenty'.split()
    if value.lower() not in words:raise ValueError('Unrecognized count in the research brief: '+value)
    return words.index(value.lower())


def group_target(match):
    label=match['group_label']
    anchors=(match['group_protein'],) if match['group_protein'] else tuple(re.findall(PROTEIN_PATTERN,label))
    return match['group_id'],label,anchors


def group_targets(text):
    targets=[group_target(match) for match in ORTHOGROUP_LINK.finditer(text)]
    targets.extend((group,'',()) for group in re.findall(r'OG\d{7}',ORTHOGROUP_LINK.sub('',text)))
    return list(dict.fromkeys(targets))


def load_brief(path):
    text=Path(path).read_text(encoding='utf-8-sig')
    sections=re.split(r'^##\s+\*\*Target\s+\d+[^\n]*\n',text,flags=re.M)
    prefix=sections[0];chunks=sections[1:]
    if len(chunks)!=3:raise ValueError('Expected three featured Target headings in Target_prioritization.md.')
    # The third featured target ends before the additional-family section.
    chunks[-1]=re.split(r'^(?:\d+[.)]\s+|#{1,6}\s*)\**Additional candidates\b',chunks[-1],flags=re.M|re.I)[0]
    features=[]
    for spec,chunk in zip(FEATURES,chunks):
        count_line=next(line[2:] for line in chunk.splitlines() if line.startswith('- ') and
                        (line[2:]=='Live counts' or 'supported' in line))
        live_counts=count_line=='Live counts'
        if spec['key']=='integrins':
            clauses=[(None,'supported','α'),(None,'supported','β')] if live_counts else re.findall(
                r'(\w+)\s+(supported|provisional|unassigned|unresolved)\s+integrin\s+(alpha|beta|α|β)',count_line,re.I)
            if not clauses:raise ValueError('Cannot read integrin α/β classifications in the priority brief.')
            metrics=[]
            for count,status,subunit in clauses:
                status='Unassigned' if status.lower() in {'unassigned','unresolved'} else status.capitalize()
                subunit='α' if subunit.lower() in {'α','alpha'} else 'β'
                metric=dict(label=f'Integrin {subunit}'+(' hypothesis' if status=='Unassigned' else '')+' · '+status.lower(),
                    count=_number(count) if count is not None else None,
                    families=('integrin_alpha' if subunit=='α' else 'integrin_beta',),classification=status)
                if status=='Unassigned':metric['hypothesis_field']='stage1_family_hypothesis'
                metrics.append(metric)
            if live_counts:
                metrics.append(dict(label='Integrin α-like Ig3 segments · supported',count=None,
                    families=('Integrin alpha-like segment (Ig3)',),classification='Supported'))
            assignments,table_start,table_end=_table_block(chunk,'Protein ID')
        else:
            count=group_count=None
            if not live_counts:
                found=re.search(r'(\d+) supported candidates across (\w+) orthogroups',count_line)
                if not found:raise ValueError('Cannot read candidate/orthogroup counts in the priority brief.')
                count,group_count=int(found[1]),_number(found[2])
            metrics=[dict(label='Supported candidates',count=count,families=spec['families'],classification='Supported'),
                     dict(label='Supported orthogroups',count=group_count,families=spec['families'],classification='Supported',orthogroups=True)]
            assignments=[];table_start=table_end=-1
        # Keep evidence paragraphs separate from the structured counts and links.
        evidence=[]
        for index,line in enumerate(chunk.splitlines()):
            if table_start<=index<table_end or not line.strip() or line.removeprefix('- ')==count_line or line.startswith('- Key orthogroups:') or line.startswith('- Representative') or re.match(r'- (?:Two|Three) S\. mansoni',line):continue
            evidence.append(line.removeprefix('- '))
        features.append({**spec,'metrics':metrics,'count_text':count_line,'groups':group_targets(chunk),
            'proteins':list(dict.fromkeys(re.findall(PROTEIN_PATTERN,ORTHOGROUP_LINK.sub(r'\g<group_label>',chunk)))),
            'evidence':evidence,'assignments':assignments})
    additional=_tabular(text,'Candidate family')
    for row in additional:
        row['families']=FAMILY_JOINS.get(row['Candidate family'],())
        row['count']=None if row['Supported proteins']=='Live' else int(re.search(r'\d+',row['Supported proteins'])[0])
        row['groups']=group_targets(row['Priority and rationale'])
    references=[]
    for match in re.finditer(CITATION_PATTERN,text):
        label,url=(match[1],match[2]) if match[1] else (match[3],match[4])
        if url not in [r['url'] for r in references]:references.append(dict(label=label,url=url))
    roadmap_rows,roadmap_start,roadmap_end=_table_block(prefix,'Candidate or orthogroup')
    roadmap=[];seen=set()
    for row in roadmap_rows:
        identity=tuple(' '.join(value.split()) for value in row.values())
        if identity not in seen:roadmap.append(row);seen.add(identity)
    prefix_lines=prefix.splitlines()
    overview=' '.join(line.strip() for line in prefix_lines[:roadmap_start] if line.strip().strip('|') and not line.startswith('#') and not re.match(r'\d+[.)]\s',line))
    context='\n'.join(prefix_lines[roadmap_end:])
    priority_context=re.split(r'^(?:\d+[.)]\s+|#{1,6}\s+)\**Recommended priority candidates\b',context,flags=re.M|re.I)[0].strip()
    _,_,additional_end=_table_block(text,'Candidate family')
    tail='\n'.join(text.splitlines()[additional_end:])
    additional_evidence=re.split(r'^(?:\d+[.)]\s+|#{1,6}\s+)\**A practical target-selection framework',
                                 tail,flags=re.M|re.I)[0].strip()
    _,_,framework_end=_table_block(text,'Evaluation criterion')
    framework_text='\n'.join(text.splitlines()[framework_end:]).strip()
    return dict(features=features,additional=additional,framework=_tabular(text,'Evaluation criterion'),
                roadmap=roadmap,references=references,overview=overview or OVERVIEW,priority_context=priority_context,
                additional_evidence=additional_evidence,framework_text=framework_text,
                repeated_roadmap_rows=len(roadmap_rows)-len(roadmap))


def protein_matches(candidates,identifier):
    """Exact full IDs or exact accession suffixes only; never a substring family guess."""
    exact=candidates[candidates.sequence_id.eq(identifier)]
    return exact if len(exact) else candidates[candidates.sequence_id.str.rsplit('__',n=1).str[-1].eq(identifier)]


def resolved_proteins(candidates,identifier,registry=None):
    matches=protein_matches(candidates,identifier)
    if matches.empty and registry:
        loci={link['protein_id'] for link in registry['protein_links']
              if link.get('published_locus')==identifier and link['match_level']=='published_named_protein'}
        matches=candidates[candidates.sequence_id.isin(loci)]
    return matches.drop_duplicates('sequence_id')


def group_candidates(candidates,identifier,anchors,registry=None):
    if not anchors:
        return candidates[candidates.orthogroup.eq(identifier)]
    ids={pid for accession in anchors for pid in resolved_proteins(candidates,accession,registry).sequence_id}
    return candidates[candidates.sequence_id.isin(ids)].drop_duplicates('sequence_id')


def assigned_groups(rows):
    return rows.loc[rows.orthogroup.str.fullmatch(r'OG\d{7}',na=False),'orthogroup'].unique().tolist()


def target_url(base,view,**selection):
    if view=='Protein dossier':return atlas_url(base,view,selection['protein'])
    parts=urlsplit(base or '')
    return urlunsplit((parts.scheme,parts.netloc,parts.path,urlencode({'view':view,**selection}),''))


def apply_target_route(candidates,params,state):
    """Apply a deep link once, before creating sidebar or destination widgets."""
    view,protein,family,group=(params.get(k,'') for k in ('view','protein','family','orthogroup'))
    from navigation import HYPOTHESIS_PAGE,PAGES
    if view=='Introduction' and (protein or params.get('classification')=='pfam_cdd'):view=HYPOTHESIS_PAGE
    route_notice=''
    if view=='Orthology' and protein:
        matches=protein_matches(candidates,protein).drop_duplicates('sequence_id')
        groups=assigned_groups(matches)
        group=groups[0] if len(matches)==len(groups)==1 else ''
        if not group:
            if matches.empty:route_notice=f'{protein} is unavailable in the current catalogue.'
            elif len(matches)>1:route_notice=f'{protein} matches multiple candidates. Use a full Atlas accession.'
            else:route_notice=f'{protein} has no assigned orthogroup in the current catalogue.'
    route=(view,protein,family,group,params.get('workspace',''),params.get('classification',''),route_notice)
    if state.get('atlas_route')==route:return
    state['atlas_route']=route
    if view in PAGES:state['atlas_page']=view
    if protein in set(candidates.sequence_id):
        state['map_candidate']=protein;state['dossier_protein']=protein
    if view=='Components' and family in set(candidates.family):
        state['catalogue_families']=[family]
        state['catalogue_species']=sorted(candidates.species.unique())
        state['catalogue_classification']='All';state['catalogue_query']=''
        state['component_section']='Candidate catalogue'
    if view=='Orthology':
        state['orthology_route_notice']=route_notice
        if group:
            state['orthology_query']=group
            state['orthology_families']=[]
            state['orthology_route_group']=group
        else:state.pop('orthology_route_group',None)
    if view=='Phylogeny' and group:state['phylogeny_route_group']=group


def _link(label,url,kind='target',title=''):
    return (f'<a class="research-link research-{kind}" href="{escape(url,quote=True)}" '
        f'target="_self" title="{escape(title or label,quote=True)}">{escape(label)}</a>')


def candidate_label(row,with_name=False,full_id=False):
    accession=row.sequence_id if full_id else row.sequence_id.rsplit('__',1)[-1]
    name=str(getattr(row,'candidate_annotation',row.family))
    return f'{name} · {accession}' if with_name else accession


def protein_links(identifier,candidates,base,registry=None,with_name=False):
    matches=resolved_proteins(candidates,identifier,registry)
    if matches.empty:return f'<span class="research-unavailable">{escape(identifier)} · Dossier unavailable</span>'
    return ' '.join(_link(candidate_label(row,with_name,len(matches)>1),
        target_url(base,'Protein dossier',protein=row.sequence_id),'protein',
        f'{candidate_label(row,True,True)} · {row.family} · {row.audit_classification}') for row in matches.itertuples())


def family_links(families,candidates,base,labels=None):
    links=[]
    for family in families:
        available=available_families((family,),candidates)
        links.extend(_link((labels or {}).get(family,name.replace('_',' ')),target_url(base,'Components',family=name),'family','Open family candidate catalogue') for name in available)
        if not available:links.append(f'<span class="research-unavailable">{escape(family)} · unavailable</span>')
    return ' '.join(links)


def available_families(families,candidates):
    from library_refresh import family_key
    wanted={family_key(alias) for family in families for alias in FAMILY_ALIASES.get(family,(family,))}
    return sorted(name for name in set(candidates.family) if family_key(name) in wanted)


def orthogroup_link(identifier,candidates,base,label='',anchors=(),registry=None):
    matches=group_candidates(candidates,identifier,anchors,registry)
    groups=assigned_groups(matches)
    if not groups:
        detail='No assigned orthogroup' if len(matches) else 'Orthogroup unavailable'
        return f'<span class="research-unavailable">{escape(label or identifier or "Candidate")} · {detail}</span>'
    links=[]
    for group in groups:
        members=matches[matches.orthogroup.eq(group)]
        if anchors:
            representative=next(members.itertuples())
            text=candidate_label(representative,True)
            href=target_url(base,'Orthology',protein=representative.sequence_id)
        else:
            text=str(members.family.value_counts().index[0])
            href=target_url(base,'Orthology',orthogroup=group)
        links.append(_link(text,href,'orthogroup',f'{group} · Open orthogroup assignments and members'))
    return ' '.join(links)


def rich_text(text,candidates,base,registry=None):
    """Safe inline links to exact records, orthogroups and publications."""
    pattern=CITATION_PATTERN+'|'+ORTHOGROUP_LINK.pattern+r'|`?(?:OG\d{7}|'+PROTEIN_PATTERN+r')`?'
    parts=[];end=0
    for match in re.finditer(pattern,text):
        parts.append(escape(text[end:match.start()]))
        token=match[0].strip('`')
        if match['group_label']:
            group,label,anchors=group_target(match)
            parts.append(orthogroup_link(group,candidates,base,label,anchors,registry))
        elif match[1] or match[3]:
            label,url=(match[1],match[2]) if match[1] else (match[3],match[4])
            parts.append(f'<a href="{escape(url,quote=True)}" target="_blank" rel="noopener noreferrer">{escape(label)} ↗</a>')
        elif re.fullmatch(PROTEIN_PATTERN,token):parts.append(protein_links(token,candidates,base,registry))
        else:parts.append(orthogroup_link(token,candidates,base))
        end=match.end()
    from scientific_text import scientific_html
    parts.append(escape(text[end:]));return scientific_html(''.join(parts))


def metric_comparison(metric,candidates):
    aliases=set(available_families(metric['families'],candidates))
    family_scope=candidates.family.isin(aliases)
    if metric.get('group_scope'):family_scope=family_scope|candidates.orthogroup.isin(metric['group_scope'])
    if metric.get('hypothesis_field') in candidates:
        from library_refresh import family_key
        wanted={family_key(alias) for family in metric['families'] for alias in FAMILY_ALIASES.get(family,(family,))}
        family_scope=family_scope|candidates[metric['hypothesis_field']].map(family_key).isin(wanted)
    if metric['classification']=='Supported':
        from functional_categories import supported_mask
        status=supported_mask(candidates)
    else:status=candidates.audit_classification.eq(metric['classification'])
    selected=candidates[family_scope & status]
    live=len(assigned_groups(selected)) if metric.get('orthogroups') else selected.sequence_id.nunique()
    return dict(label=metric['label'],brief=metric['count'],live=int(live),matches=metric['count'] in (None,live))


def comparisons(brief,candidates):
    rows=[]
    for feature in brief['features']:
        rows.extend(dict(category=feature['label'],**metric_comparison(m,candidates)) for m in feature['metrics'])
    for row in brief['additional']:
        groups={group for ident,_,anchors in row['groups']
                for group in assigned_groups(group_candidates(candidates,ident,anchors))} if not row['families'] else ()
        rows.append(dict(category=row['Candidate family'],**metric_comparison(dict(label='Supported candidates',count=row['count'],families=row['families'],group_scope=groups,classification='Supported'),candidates)))
    return rows


def _reference_links(registry,families,candidates,cited_in=''):
    from literature import evidence_for
    if not registry:
        return ''
    refs=registry['references']
    ids=sorted({link['reference_id'] for family in available_families(families,candidates)
                for link in evidence_for(registry,family)})
    cited_urls={(match[2] or match[4]).rstrip('/').casefold()
                for match in re.finditer(CITATION_PATTERN,cited_in)}
    return ' '.join(f'<a href="{escape(refs[rid]["doi_url"])}" target="_blank" rel="noopener">{rid}</a>'
                    for rid in ids if refs[rid]['doi_url'].rstrip('/').casefold() not in cited_urls)


def priority_trace(brief,candidates,registry):
    """Connect the brief's representatives and orthogroups to scoped registry evidence."""
    from literature import evidence_for
    targets=[(feature['label'],feature['proteins'],feature['groups'],feature['families'])
             for feature in brief['features']]
    targets.extend((row['Candidate family'],re.findall(PROTEIN_PATTERN,row['Representative S. mansoni IDs']),
                    row['groups'] if not row['families'] else (),row['families']) for row in brief['additional'])
    for row in brief['roadmap']:
        label=row['Candidate or orthogroup']
        display=ORTHOGROUP_LINK.sub(lambda match:match['group_label'],label)
        targets.append((display,re.findall(PROTEIN_PATTERN,display),group_targets(label),()))
    rows=[]
    for label,proteins,targets_by_group,families in targets:
        ids={pid for accession in proteins for pid in resolved_proteins(candidates,accession,registry).sequence_id}
        groups={group for ident,_,anchors in targets_by_group
                for group in assigned_groups(group_candidates(candidates,ident,anchors,registry))}
        scoped=candidates[candidates.sequence_id.isin(ids)|candidates.orthogroup.isin(groups)]
        if scoped.empty and families:
            scoped=candidates[candidates.family.isin(available_families(families,candidates))]
        for row in scoped.drop_duplicates('sequence_id').itertuples():
            links=evidence_for(registry,row.family,row.sequence_id)
            for link in links or [{}]:
                rid=link.get('reference_id','')
                rows.append(dict(priority=label,protein_id=row.sequence_id,protein_name=row.candidate_annotation,family=row.family,
                                 priority_scope='Representative accession' if row.sequence_id in ids else
                                 'Orthogroup context' if row.orthogroup in groups else 'Family context',
                                 orthogroup=row.orthogroup,grade=row.grade,support=row.family_support_level,
                                 reference_id=rid,match_level=link.get('match_level',''),
                                 doi_url=registry['references'].get(rid,{}).get('doi_url',''),
                                 evidence_note=link.get('note','')))
    return rows


def feature_card(feature,candidates,base,registry=None):
    render=partial(rich_text,candidates=candidates,base=base,registry=registry)
    metrics=''
    for metric in feature['metrics']:
        comparison=metric_comparison(metric,candidates)
        badge=metric['classification'].lower()
        diff=f'<span class="research-difference">Brief count: {comparison["brief"]:,}</span>' if not comparison['matches'] else ''
        metrics+=f'<div class="research-metric {badge}"><strong>{comparison["live"]:,}</strong><span>{escape(metric["label"])}</span>{diff}</div>'
    evidence=''.join('<p>'+render(p)+'</p>' for p in feature['evidence'])
    for row in feature['assignments']:
        identifier=row['Protein ID']
        current=resolved_proteins(candidates,identifier,registry)
        assignment=' / '.join(dict.fromkeys(f'{r.family} ({r.audit_classification.lower()})'
                                            for r in current.itertuples()))
        evidence+='<p>'+render(' · '.join(filter(None,(identifier,assignment,row['Main justification']))))+'</p>'
    group_links=' '.join(orthogroup_link(group,candidates,base,label,anchors,registry)
                         for group,label,anchors in feature['groups'])
    proteins=' '.join(protein_links(pid,candidates,base,registry,with_name=True) for pid in feature['proteins'])
    references=_reference_links(registry,feature['families'],candidates,cited_in='\n'.join(feature['evidence']))
    return (f'<article class="research-card" aria-label="{escape(feature["label"])}">'
        f'<h3>{escape(feature["label"])}</h3><div class="research-metrics">{metrics}</div>'
        f'<p class="research-objective">{escape(feature["objective"])}</p>'
        f'<div class="research-card-label">Explore families</div><div class="research-links">{family_links(feature["families"],candidates,base)}</div>'
        f'<div class="research-card-label">Explore groups by family or protein</div><div class="research-links">{group_links}</div>'
        f'<div class="research-card-label">Representative proteins</div><div class="research-links">{proteins}</div>'
        f'<div class="research-next"><span>Next investigation</span><p>{escape(feature["next"])}</p></div>'
        f'<details><summary>Evidence & interpretation</summary><div class="research-evidence"><span class="research-tag published">Published evidence / research context</span>{evidence}<p>{references}</p></div></details></article>')


_PROGRAMME_LINK = re.compile(
    r'\[(?P<label>[^\]\n]+)\]\((?P<url>https://[^\s)]+|[?][^\s)]+)\)'
    rf'|(?<![\w./])(?P<id>{PROTEIN_PATTERN}|OG\d{{7}})(?![\w])'
)
ENA_FAMILIES = ('Ena/VASP family', 'Incomplete Ena/VASP family')
ENA_REPRESENTATIVES = ('MS3_00004561', 'Smp_039870', 'Smp_171040')
SIGNALLING_FAMILIES = (
    'C1-containing PIK3R/p85-like class IA PI3K regulatory subunit',
    'AKT/PKB-family kinase with C-terminal PICOT-like glutaredoxin domain',
)


def programme_markdown(text, candidates, base, registry=None):
    """Preserve the source Markdown while rebasing its Atlas links."""
    def rewrite(match):
        label = match['label']
        if label is not None:
            route = ORTHOGROUP_LINK.fullmatch(match[0])
            if route is None:
                return match[0]
            group, _, anchors = group_target(route)
            groups = assigned_groups(group_candidates(candidates, group, anchors, registry))
            if anchors:
                label = re.sub(r'\bOG\d{7}\b', groups[0] if len(groups) == 1 else '', label)
                label = re.sub(r'\s*\(\s*\)', '', label)
            if len(groups) == 1:
                return _link(label, target_url(base, 'Orthology', orthogroup=groups[0]), 'orthogroup')
            if len(anchors) == 1:
                return protein_links(anchors[0], candidates, base, registry)
            return escape(label)
        identifier = match['id']
        if identifier.startswith('OG'):
            if assigned_groups(group_candidates(candidates, identifier, ())):
                return _link(identifier, target_url(base, 'Orthology', orthogroup=identifier), 'orthogroup')
            return escape(identifier) + ' · Orthogroup unavailable'
        return protein_links(identifier, candidates, base, registry)

    return _PROGRAMME_LINK.sub(rewrite, text)


def programme_inventory(candidates):
    """Use distinct catalogue proteins and explicitly scoped orthogroups."""
    frame = candidates.drop_duplicates('sequence_id')
    tetraspanins = frame[frame.family.isin(available_families(('tetraspanin_like',), frame))]
    ena = frame[frame.family.isin(ENA_FAMILIES)]
    taxon = frame.get('Taxonomic_class')
    restricted = taxon.fillna('').str.strip().str.casefold().eq('platyhelminthes-only') if taxon is not None else None
    actin = frame[frame.orthogroup.isin({'OG0005518', 'OG0003406', 'OG0012338', 'OG0006858'})]
    if restricted is not None:
        actin = actin[restricted.loc[actin.index]]
    core_actin = actin[actin.Adhesome_tier.eq('Core-supporting actin module')] if 'Adhesome_tier' in actin else None
    return {
        'tetraspanins': len(tetraspanins),
        'tetraspanin_groups': len(assigned_groups(tetraspanins)),
        'restricted_tetraspanins': int(restricted.loc[tetraspanins.index].sum()) if restricted is not None else None,
        'restricted_actin': len(actin) if restricted is not None else None,
        'restricted_actin_groups': len(assigned_groups(actin)) if restricted is not None else None,
        'core_restricted_actin': len(core_actin) if restricted is not None and core_actin is not None else None,
        'ena': ena,
    }


def _programme_body(text, index, inventory):
    if index == 1 and inventory['restricted_tetraspanins'] is not None:
        text = re.sub(
            r'The curated repertoire contains [\d,]+ tetraspanin candidates distributed across [\d,]+ orthogroups, '
            r'including [\d,]+ candidates with external reference representation restricted to the sampled Platyhelminthes proteomes\.',
            f"The curated repertoire contains **{inventory['tetraspanins']:,} tetraspanin candidates** across "
            f"**{inventory['tetraspanin_groups']:,} orthogroups**, including **{inventory['restricted_tetraspanins']:,} candidates** "
            'with external reference representation restricted to the sampled Platyhelminthes proteomes.',
            text, count=1,
        )
    if index == 3 and inventory['restricted_actin'] is not None:
        text = re.sub(r'within (?:four|\d+) orthogroups', f"within **{inventory['restricted_actin_groups']} orthogroups**",
                      text, count=1)
        if inventory['core_restricted_actin'] is not None:
            text = re.sub(
                r'Of the \d+ catalogue candidates in these orthogroups, \d+ are assigned to the core-supporting actin module\.',
                f"Of the **{inventory['restricted_actin']} catalogue candidates** in these orthogroups, "
                f"**{inventory['core_restricted_actin']}** are assigned to the core-supporting actin module.", text, count=1,
            )
    return text


def _ena_programme_links(candidates, base, inventory, registry):
    import streamlit as st

    ena = inventory['ena']
    if ena.empty:
        return
    groups = assigned_groups(ena)
    group_links = ' '.join(_link(group, target_url(base, 'Orthology', orthogroup=group), 'orthogroup')
                           for group in groups)
    st.markdown('#### Ena/VASP in the current catalogue')
    st.markdown(
        f"**{len(ena)} candidates** across **{ena.species.nunique()} species**. "
        + ' · '.join(f'{count} {family}' for family, count in ena.family.value_counts().items())
    )
    if 'Taxonomic_class' in ena and ena.Taxonomic_class.eq('Broad bilaterian').all():
        st.caption('The catalogue classifies these Ena/VASP candidates as Broad bilaterian. The flatworm-restricted count above covers the four Actin, ADF/Cofilin and Profilin orthogroups.')
    st.markdown('<div class="research-links">' + family_links(tuple(ena.family.unique()), candidates, base)
                + ' ' + group_links + '</div>', unsafe_allow_html=True)
    for identifier in ENA_REPRESENTATIVES:
        rows = resolved_proteins(ena, identifier, registry)
        if rows.empty:
            continue
        for row in rows.itertuples():
            name = _link(candidate_label(row, True), target_url(base, 'Protein dossier', protein=row.sequence_id), 'protein')
            confidence = getattr(row, 'Classification_confidence', '')
            label = f'{name} · {escape(row.family)}'
            if isinstance(confidence, str) and confidence.strip():
                label += f' · {escape(confidence)}'
            st.markdown(label, unsafe_allow_html=True)


def _signalling_programme_links(candidates, base):
    import streamlit as st

    selected = candidates[candidates.family.isin(SIGNALLING_FAMILIES)].drop_duplicates('sequence_id')
    if selected.empty:
        return
    st.markdown('#### Divergent signalling candidates in the current catalogue')
    for family, members in selected.groupby('family', sort=False):
        links = family_links((family,), candidates, base)
        orthology = ' '.join(_link(group, target_url(base, 'Orthology', orthogroup=group), 'orthogroup')
                             for group in assigned_groups(members))
        dossiers = ' '.join(_link(candidate_label(row), target_url(base, 'Protein dossier', protein=row.sequence_id),
                                   'protein', candidate_label(row, True)) for row in members.itertuples())
        st.markdown(f'<div class="research-links"><strong>{len(members)} candidates</strong> {links} {orthology}'
                    f'</div><div class="research-links">{dossiers}</div>', unsafe_allow_html=True)


def programme_trace(brief, candidates, registry):
    items = []
    for index, item in enumerate(brief['programmes'], 1):
        text = item['text']
        proteins = re.findall(PROTEIN_PATTERN, text)
        if index == 5:
            proteins.extend(candidates.loc[candidates.family.isin(SIGNALLING_FAMILIES), 'sequence_id'])
        items.append(dict(label=item['title'], families=(),
                          proteins=list(dict.fromkeys(proteins)), groups=group_targets(text)))
    return priority_trace(dict(features=items, additional=[], roadmap=[]), candidates, registry)


def research_programmes_panel(brief, candidates, base, source, registry=None):
    import streamlit as st

    inventory = programme_inventory(candidates)
    st.header('Research priorities and target discovery', anchor='research-priorities')
    st.markdown(brief['overview'])
    programmes, validation = st.tabs(['Five research programmes', 'Target selection and validation'],
                                      key='research_explorers')
    with programmes:
        with st.container(key='research_programme_grid', gap='small'):
            for i, item in enumerate(brief['programmes'], 1):
                if i % 2 == 1:
                    columns = st.columns(2, gap='small')
                with columns[(i - 1) % 2], st.container(border=True, key=f'research_programme_{i}'):
                    st.markdown(
                        f'<div class="research-programme"><span class="research-programme-icon" aria-hidden="true"></span>'
                        f'<h3>{escape(item["title"])}</h3><p>{escape(item["focus"])}</p>'
                        f'<p class="research-programme-basis">{escape(item["evidence"])}</p></div>',
                        unsafe_allow_html=True,
                    )
                    with st.expander(f'Explore programme {i}'):
                        body = _programme_body(item['text'], i, inventory)
                        st.markdown(programme_markdown(body, candidates, base, registry), unsafe_allow_html=True)
                        if i == 3:
                            _ena_programme_links(candidates, base, inventory, registry)
                        elif i == 5:
                            _signalling_programme_links(candidates, base)
    with validation:
        st.markdown(programme_markdown(brief['validation'], candidates, base, registry), unsafe_allow_html=True)
    with st.expander('Research brief and evidence downloads'):
        st.download_button('Download research-priority brief', source.read_bytes(), source.name, 'text/markdown')
        if registry:
            from literature import tsv
            st.download_button('Download candidate-to-reference traceability',
                tsv(programme_trace(brief, candidates, registry)), 'priority_reference_trace.tsv',
                'text/tab-separated-values')


def research_priorities_panel(candidates,base,source,registry=None):
    import pandas as pd
    import streamlit as st
    if not source.exists():
        st.info('Research priorities will be updated when Target_prioritization.md is available.');return
    source_text = source.read_text(encoding='utf-8-sig')
    programme_brief = load_programme_brief(source_text)
    if programme_brief:
        research_programmes_panel(programme_brief, candidates, base, source, registry)
        return
    if not re.search(r'^##\s+\*\*Target\s+\d+', source_text, re.M):
        st.markdown(programme_markdown(source_text, candidates, base, registry), unsafe_allow_html=True)
        return
    try:brief=load_brief(source)
    except (ValueError,StopIteration) as error:
        st.warning('The research-priority brief needs a format update: '+str(error));return
    render=partial(rich_text,candidates=candidates,base=base,registry=registry)
    st.markdown('<section class="research-intro"><h2 id="research-priorities">Research Priorities & Target Discovery</h2><p>'+render(brief.get('overview',OVERVIEW))+'</p></section>',unsafe_allow_html=True)
    st.caption('Counts, names and links follow the current candidate workbook. Select a protein for its dossier or its orthogroup for the member list.')
    checks=comparisons(brief,candidates)
    differences=[r for r in checks if not r['matches']]
    if differences:st.warning(f'{len(differences)} count(s) have changed since the brief was written. Cards show the live catalogue counts.')
    featured,framework,roadmap=st.tabs(['Featured priorities','Target-selection framework','Experimental roadmap'],
                                      key='research_explorers')
    with featured:
        if brief['priority_context']:
            st.markdown(render(brief['priority_context']),unsafe_allow_html=True)
        st.markdown('<div class="research-grid">'+''.join(feature_card(f,candidates,base,registry) for f in brief['features'])+'</div>',unsafe_allow_html=True)
        with st.expander('Additional Adhesome Targets for Functional Investigation'):
            cards=[]
            for row in brief['additional']:
                check=next(r for r in checks if r['category']==row['Candidate family'])
                diff=f'<p class="research-difference">Brief count: {check["brief"]:,}</p>' if not check['matches'] else ''
                count_label=f'{check["live"]:,} supported candidates'
                rationale=row['Priority and rationale']
                proteins=' '.join(protein_links(pid,candidates,base,registry,with_name=True)
                                  for pid in re.findall(PROTEIN_PATTERN,row['Representative S. mansoni IDs']))
                references=_reference_links(registry,row['families'],candidates,cited_in=rationale)
                cards.append('<article class="research-additional"><h4>'+escape(row['Candidate family'])+'</h4><span class="research-tag supported">'+escape(count_label)+'</span>'+diff+
                    '<p>'+render(rationale)+'</p><div class="research-links">'+family_links(row['families'],candidates,base)+'</div><div class="research-links">'+proteins+'</div>'+
                    ('<p>'+references+'</p>' if references else '')+'</article>')
            st.markdown('<div class="research-additional-grid">'+''.join(cards)+'</div>',unsafe_allow_html=True)
            if brief.get('additional_evidence'):
                st.markdown('#### Evidence and expanded family priorities')
                st.markdown(render(brief['additional_evidence']),unsafe_allow_html=True)
    with framework:
        st.markdown('#### Match the evidence to the development objective')
        mode=st.radio('Compare target-development routes',['Side by side','Vaccine / antibody candidates','Small-molecule drug candidates'],horizontal=True,key='research_framework')
        columns=['Evaluation criterion']
        if mode!='Small-molecule drug candidates':columns.append('Vaccine/antibody candidate')
        if mode!='Vaccine / antibody candidates':columns.append('Small-molecule drug candidate')
        headings={'Accessibility':'Target accessibility','Selectivity':'Host–parasite selectivity','Feasibility':'Experimental feasibility'}
        header=''.join('<th scope="col">'+escape(c)+'</th>' for c in columns)
        rows=''.join('<tr>'+''.join('<th scope="row">'+escape(headings.get(row[c],row[c]))+'</th>' if c==columns[0] else '<td>'+escape(row[c])+'</td>' for c in columns)+'</tr>' for row in brief['framework'])
        st.markdown('<div class="research-matrix"><table><thead><tr>'+header+'</tr></thead><tbody>'+rows+'</tbody></table></div>',unsafe_allow_html=True)
        st.caption('A qualitative decision framework; no new numerical priority score is calculated. The existing Components prioritization analysis remains available.')
        if brief.get('framework_text'):st.markdown(render(brief['framework_text']),unsafe_allow_html=True)
    with roadmap:
        st.markdown('#### From Computational Candidates to Experimental Validation')
        st.caption('Proposed first investigations from the research brief. These steps are a research plan, not completed experimental results.')
        if brief.get('repeated_roadmap_rows'):st.caption(f'{brief["repeated_roadmap_rows"]} repeated roadmap entry displayed once; the complete original brief is available for download.')
        items=[]
        for i,row in enumerate(brief['roadmap'],1):
            target=render(row['Candidate or orthogroup'])
            name=row['Candidate or orthogroup']
            if name.endswith(' representatives'):
                families=tuple(name.removesuffix(' representatives').split('/'))
                if all(available_families((family,),candidates) for family in families):target=family_links(families,candidates,base)+' representatives'
            items.append(f'<article class="research-step"><span class="research-step-number">{i:02}</span><div><div class="research-card-label">{escape(row["Development objective"])}</div><h4>{target}</h4><p>{escape(row["First decisive experiment or analysis"])}</p><span class="research-tag proposed">Proposed investigation</span></div></article>')
        st.markdown('<div class="research-roadmap">'+''.join(items)+'</div>',unsafe_allow_html=True)
    with st.expander('Research references'+(' & count mismatches' if differences else '')):
        st.caption('Live counts use unique protein IDs and the audited support designations. Specific and broad family support contribute to the supported totals. Orthogroup counts use supported members only.')
        for ref in brief['references']:st.markdown(f'[{ref["label"]}]({ref["url"]})')
        if differences:
            st.dataframe(pd.DataFrame(differences).drop(columns='matches').rename(columns={'category':'Research category','label':'Measure','brief':'Research brief','live':'Live catalogue'}),hide_index=True,width='stretch')
        counts=['| Target | Measure | Current count |','| --- | --- | --- |']
        counts.extend(f'| {row["category"]} | {row["label"]} | {row["live"]:,} |' for row in checks)
        download=source.read_text(encoding='utf-8-sig').rstrip()+'\n\n## Catalogue counts at download\n\n'+'\n'.join(counts)+'\n'
        st.download_button('Download research-priority brief',download,source.name,'text/markdown')
        if registry:
            from literature import tsv
            st.download_button('Download candidate-to-reference traceability',tsv(priority_trace(brief,candidates,registry)),
                               'priority_reference_trace.tsv','text/tab-separated-values')
