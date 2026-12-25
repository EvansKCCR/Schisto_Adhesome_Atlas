"""Multi-species Schisto-Adhesome Atlas application."""
from pathlib import Path
from decimal import Decimal
from html import escape
from runpy import run_path
import sys
ATLAS_ROOT=Path(__file__).resolve().parents[1]
for directory in (ATLAS_ROOT/'main',ATLAS_ROOT/'branding',ATLAS_ROOT/'maintenance_directories'):
    location=str(directory)
    if location not in sys.path:sys.path.insert(0,location)
import json
import logging
import time
from zipfile import BadZipFile
import pandas as pd
import plotly.express as px
import streamlit as st
from atlas_styles import apply_style
from atlas_portal import open_catalogue_search,overview_dashboard,portal_navigation
from data import (ROOT,SCHEMA_VERSION,load_catalogue,load_sequences,dossier_evidence,catalogue_motifs,with_motif_context,
                  optional_candidate_sheet,fingerprint,source_files,fasta_export,family_audit_table,
                  annotate_motif_sites,remove_absence_flags)
from atlas_paths import WEIGHTED_LIBRARY,compressed_path,consensus_root,read_text_asset
from motif_library import (CANDIDATE_FEATURE_FILE,CANDIDATE_FEATURE_SECTIONS,EVOLUTIONARY_REPORT,
                           general_inventory,general_members,load_candidate_features,load_evolutionary,read_general,specific_files)
from evidence_display import project_evidence,motif_tables
from figure_exports import plotly_chart,figure_download_settings
from curated_network import consensus_panel
from orthology_explorer import orthology_panel
from phylogeny_view import phylogeny_panel,candidate_tree_index
from string_workbench import string_panel
from smart_links import smart_panel
from linked_explorer import linked_explorer_html
from simulator import simulator_html,SIMULATOR_FILE,SimulatorAssetsError
from feedback import feedback_panel
from branding import identity_banner,creator_credit
from candidate_profiles import profile_payload,candidate_map_html,atlas_url,strip_candidate_profiles
from research_priorities import apply_target_route
from library_refresh import map_family_ids,refresh_family_html
from source_watch import reconcile_selections,watch_sources
from functional_categories import (DEFAULT_NETWORK_CONFIDENCE,NETWORK_CONFIDENCE_LEVELS,
                                   candidate_classification_bases,candidate_confidence_levels)
from functional_categories_view import component_summary_panel,functional_category_panel
from navigation import HYPOTHESIS_PAGE,hypothesis_url
from literature import build_registry
from literature_view import evidence_panel,registry_panel,interaction_panel
apply_style()

@st.cache_data(show_spinner='Reading current annotation library…',max_entries=1)
def cached_catalogue(signature,schema_version):return load_catalogue()


@st.cache_data(show_spinner=False,max_entries=1)
def cached_literature(signature,_candidates):
    return build_registry(ROOT,_candidates)


loaded_signature=fingerprint()
try:
    all_candidates,topology=cached_catalogue(loaded_signature,SCHEMA_VERSION)
    literature=cached_literature(loaded_signature,all_candidates)
except (OSError,ValueError,KeyError,BadZipFile) as error:
    st.warning('Waiting for a complete, readable source library: '+str(error))
    retry_at=st.session_state.setdefault('atlas_source_retry_at',time.monotonic()+30)
    @st.fragment(run_every='30s')
    def retry_sources():
        if time.monotonic()>=retry_at:
            st.session_state.pop('atlas_source_retry_at',None);st.rerun()
        st.caption('Finish saving or uploading the source files. The Atlas will retry automatically in 30 seconds.')
    retry_sources();st.stop()
st.session_state.pop('atlas_source_retry_at',None)
from scientific_text import register_species,install_browser_typography
if register_species(all_candidates.species.dropna().unique()):install_browser_typography()
reconcile_selections(st.session_state,all_candidates)
requested_protein=st.query_params.get('protein','')
requested_view=st.query_params.get('view','')
apply_target_route(all_candidates,st.query_params,st.session_state)
app_url=st.context.url or ''

@st.cache_data(show_spinner='Preparing connected adhesome families…',max_entries=4)
def cached_hypothesis(signature,path,include_unconnected,requested_family,_candidates,_literature):
    template=strip_candidate_profiles(read_text_asset(path))
    html=refresh_family_html(template,_candidates,ROOT,_literature,
        connected_only=not include_unconnected,include_family=requested_family,compact=True)
    scoped=_candidates[_candidates.family.isin(map_family_ids(html))]
    labels=scoped.set_index('sequence_id').display_annotation.to_dict()
    profiles=profile_payload(scoped,motifs=catalogue_motifs(scoped,ROOT),root=ROOT,literature=_literature)
    simulator=consensus_root(ROOT)/Path(SIMULATOR_FILE).name
    simulation=None
    if simulator.is_file():
        try:
            simulation=simulator_html(simulator,scoped,_literature)
        except (FileNotFoundError,SimulatorAssetsError):
            logging.getLogger(__name__).exception('Could not load the linked simulator.')
    return html,labels,profiles,simulation


@st.cache_data(show_spinner='Reading candidate domain and orthology records…',max_entries=8)
def cached_dossier(signature,protein):return dossier_evidence(protein)


@st.cache_data(show_spinner='Reading motif evidence…',max_entries=1)
def cached_motifs(signature,_candidates,protein=None):return catalogue_motifs(_candidates,ROOT,protein)


@st.cache_data(show_spinner=False,max_entries=2)
def cached_candidate_features(signature):return load_candidate_features(ROOT)


@st.cache_data(show_spinner='Reading protein sequences…',max_entries=1)
def cached_sequences(signature,protein=None):
    sequences,_,conflicts=load_sequences(ROOT,protein)
    return sequences,conflicts


@st.cache_data(show_spinner=False,max_entries=4)
def cached_candidate_sheet(signature,sheet):return optional_candidate_sheet(sheet)


def table(frame,*,clean=True,compact=False):
    shown=project_evidence(frame,compact=compact) if clean else frame.copy()
    if not len(shown.columns):
        st.info('No populated evidence fields are available for this selection.')
        return
    evalues={c for c in shown if str(c).lower().replace('-','').replace('_','').replace(' ','').endswith('evalue')}
    for c in shown:
        if c in evalues:shown[c]=pd.to_numeric(shown[c],errors='coerce')
        elif shown[c].dtype==object: shown[c]=shown[c].fillna('').astype(str)
    labels={'sequence_id':'Protein ID','catalogue_family':'Current family','catalogue_species':'Current species',
        'candidate_annotation':'Protein annotation','motif_id':'Motif rule','parent_rule_id':'Parent motif rule',
        'motif_function':'Motif or feature','representative_peptide':'Peptide','matched_sequence':'Matched sequence',
        'start_aa':'Start (aa)','end_aa':'End (aa)','reassessed_context_tier':'Context tier',
        'evaluation_status':'Evaluation status','observed_component_score':'Component support',
        'evaluated_fraction':'Assessment coverage','context_explanation':'Context requirements / hypothesis',
        'source_ELM_classes':'ELM classes','orthogroup':'Orthogroup'}
    config={c:label for c,label in labels.items() if c in shown}
    if 'catalogue_family' in shown and 'family' in shown:config['family']='Library family'
    if 'catalogue_species' in shown and 'species' in shown:config['species']='Library species'
    config.update({c:st.column_config.NumberColumn('E-value' if str(c).lower()=='evalue' else str(c).replace('_',' '),
        format='scientific') for c in evalues})
    st.dataframe(shown,hide_index=True,width='stretch',column_config=config)

def download(frame,name,label='Download table CSV'):
    st.download_button(label,frame.to_csv(index=False),name,'text/csv')


def consolidated_architecture_html(candidates,row):
    """Build a compact orthogroup-level schematic from curated domain calls."""
    import re

    orthogroup=str(row.get('orthogroup','')).strip()
    if not orthogroup or orthogroup.lower() in {'nan','none'}:
        return ''
    members=candidates[candidates.orthogroup.astype(str).eq(orthogroup)].copy()
    if 'Consolidated_architecture' not in members:
        return ''

    parsed=[]
    pattern=re.compile(r'(.+?)\s*\((\d+)\s*[-–]\s*(\d+)\)')
    for _,member in members.iterrows():
        architecture=member.get('Consolidated_architecture')
        if not isinstance(architecture,str) or not architecture.strip():
            continue
        domains=[]
        for part in architecture.split('->'):
            match=pattern.fullmatch(part.strip())
            if match:
                name,start,end=match.groups()
                domains.append((name.strip(),int(start),int(end)))
        if domains:
            signature=tuple(name.casefold() for name,_,_ in domains)
            parsed.append((signature,domains,str(member.get('sequence_id',''))))
    if not parsed:
        return ''

    variants={}
    for signature,domains,protein_id in parsed:
        variant=variants.setdefault(signature,{'domains':domains,'proteins':set()})
        if protein_id:
            variant['proteins'].add(protein_id)
    ordered=sorted(variants.items(),key=lambda item:(-len(item[1]['proteins']),item[0]))
    selected_arch=row.get('Consolidated_architecture')
    selected_names=tuple(name.casefold() for name,_,_ in pattern.findall(selected_arch)) if isinstance(selected_arch,str) else ()
    ordered.sort(key=lambda item:(item[0]!=selected_names,-len(item[1]['proteins']),item[0]))
    family=escape(str(row.get('family','Protein family')))
    total=members.sequence_id.nunique()
    width=1000
    card_parts=[]
    palette=(('#5f8fbe','#315f8c'),('#399e91','#217d73'),('#b088c2','#805992'),
             ('#e6b85f','#b58a35'),('#b8bdc6','#737982'))
    for index,(signature,variant) in enumerate(ordered[:8]):
        domains=variant['domains']
        low=min(start for _,start,_ in domains)
        high=max(end for _,_,end in domains)
        span=max(high-low+1,1)
        # Keep short domains legible while retaining their relative placement.
        usable_width=900-8*(len(domains)-1)
        widths=[max(86,(end-start+1)/span*900) for _,start,end in domains]
        total_width=sum(widths)
        widths=[value/total_width*usable_width for value in widths]
        x=50
        svg=[f'<svg class="arch-svg" viewBox="0 0 {width} 78" role="img" aria-label="Domain architecture variant">',
             '<line x1="45" y1="43" x2="955" y2="43" stroke="#9a9a9a" stroke-width="6"/>']
        for domain_index,((name,start,end),block_width) in enumerate(zip(domains,widths)):
            fill,stroke=palette[domain_index % len(palette)]
            block_x=x
            svg.append(f'<rect x="{block_x:.1f}" y="13" width="{block_width:.1f}" height="58" rx="15" fill="{fill}" stroke="{stroke}" stroke-width="2"/>')
            label=escape(name)
            svg.append(f'<text x="{block_x+block_width/2:.1f}" y="48" text-anchor="middle" dominant-baseline="middle" textLength="{max(block_width-16,24):.1f}" lengthAdjust="spacingAndGlyphs">{label}</text>')
            x+=block_width+8
        svg.append('</svg>')
        count=len(variant['proteins'])
        card_parts.append(f'<div class="arch-variant">{''.join(svg)}<div class="arch-count">{count} protein'+('s' if count!=1 else '')+'</div></div>')
    extra=len(ordered)-len(card_parts)
    more=f'<div class="arch-more">{extra} additional architecture variant'+('s' if extra!=1 else '')+' omitted</div>' if extra>0 else ''
    return (f'<section class="consolidated-architecture"><div class="arch-title">{family}</div>'
            f'{''.join(card_parts)}{more}<div class="arch-meta">{escape(orthogroup)} · {total} proteins in orthogroup</div>'
            '<style>.consolidated-architecture{font-family:Arial,sans-serif;border:1px solid #dedede;border-radius:14px;padding:14px 12px 10px;background:#fff;margin:8px 0 16px}.arch-title{font-weight:700;font-size:16px;margin:0 0 2px}.arch-svg{display:block;width:100%;height:auto;overflow:visible}.arch-svg text{font-size:20px;fill:#26313e}.arch-variant{margin:0 0 2px}.arch-count,.arch-meta,.arch-more{font-size:12px;color:#777;margin:1px 0 8px}.arch-meta{margin:0}.arch-more{margin-top:4px}</style></section>')

def motif_evidence_tables(rows,filename,label):
    if rows.empty:
        st.info('No evidence records match the current selection.')
        return
    primary,supporting=motif_tables(rows)
    table(primary,clean=False)
    if len(supporting.columns):
        with st.expander('Supporting molecular evidence and provenance'):
            table(supporting,clean=False)
    download(rows,filename,label)


def motif_view(sites,key='motifs',general=False):
    st.subheader('Motif context evidence')
    sites=annotate_motif_sites(sites,all_candidates)
    repeated=sites.attrs['motif_annotation_summary']['repeated_protein_ids']
    if repeated:st.caption(f'{len(repeated)} protein ID(s) have multiple catalogue records. Distinct annotation labels are combined here; each motif site is retained once.')
    a,b=st.columns(2)
    names=a.multiselect('Motif function',sorted(sites.motif_function.dropna().unique()),key=key+'_function')
    tiers=b.multiselect('Motif context tier',sorted(sites.reassessed_context_tier.dropna().unique()),key=key+'_tier')
    if names:sites=sites[sites.motif_function.isin(names)]
    if tiers:sites=sites[sites.reassessed_context_tier.isin(tiers)]
    st.caption('The primary table summarizes motif or molecular-feature assignments. Detailed context, assessed requirements and source evidence appear below.')
    record_label='Motif sites' if general else 'Evidence records'
    for col,label,value in zip(st.columns(3),[record_label,'Proteins','Functions'],[len(sites),sites.sequence_id.nunique(),sites.motif_function.nunique()]):col.metric(label,value)
    if len(sites):
        counts=sites.groupby(['motif_function','reassessed_context_tier']).size().reset_index(name=record_label)
        plotly_chart(px.bar(counts,x='motif_function',y=record_label,color='reassessed_context_tier'),width='stretch')
    motif_evidence_tables(sites,key+'_sites.csv','Download complete motif evidence CSV')

@st.cache_data(show_spinner='Reading a general motif workbook…',max_entries=8)
def general_screen(signature,name,protein):
    return read_general(ROOT,general_inventory(ROOT),name,protein)

@st.cache_data(show_spinner=False,max_entries=3)
def phylogeny_links(signature,_candidates):
    return candidate_tree_index(ROOT,_candidates)


@st.cache_data(show_spinner='Reading evolutionary motif reports…',max_entries=1)
def evolutionary_motifs(signature):
    return load_evolutionary(ROOT)


def evolutionary_motif_view(rows,key):
    st.subheader('Evolutionary motif variants')
    if rows.empty:
        st.info('No evolutionary motif variants match this protein or catalogue selection.')
        return
    rows=annotate_motif_sites(rows,all_candidates)
    st.caption('Each row records a reported variant at a protein locus. Evaluation, conservation and scoring eligibility follow the source reports.')
    filters=[('parent_rule_id','Motif rule'),('evaluation_status','Evaluation status'),
             ('motif_conservation_status','Conservation status')]
    for column,(field,label) in zip(st.columns(3),filters):
        values=column.multiselect(label,sorted(rows[field].unique()),key=f'{key}_evolutionary_{field}')
        if values:rows=rows[rows[field].isin(values)]
    for column,label,count in zip(st.columns(3),['Variant records','Loci','Proteins'],
        [len(rows),rows.loc[rows.locus_id.ne(''),['sequence_id','locus_id']].drop_duplicates().shape[0],rows.sequence_id.nunique()]):
        column.metric(label,count)
    motif_evidence_tables(rows,key+'_evolutionary_motifs.csv','Download complete evolutionary motif records')


def candidate_feature_view(pool,key,protein):
    st.subheader('Candidate motif and catalytic library')
    try:
        library=cached_candidate_features(loaded_signature)
    except (OSError,ValueError) as error:
        st.info(f'The candidate motif and catalytic library needs a readable source table. {error}')
        return
    if library is None:
        st.info('The candidate motif and catalytic library is unavailable.')
        return
    rows=library[library.candidate_id.isin(pool.sequence_id)]
    if protein is None:
        filters=(('species','Species'),('audited_family','Family'),('candidate_id','Candidate'))
        labels=rows.drop_duplicates('candidate_id').set_index('candidate_id').candidate_name.to_dict()
        for column,(field,label) in zip(st.columns(3),filters):
            options=sorted(rows[field].unique())
            widget_key=f'{key}_candidate_features_{field}'
            if widget_key in st.session_state:
                st.session_state[widget_key]=[value for value in st.session_state[widget_key] if value in options]
            kwargs={'format_func':lambda pid: f'{pid} · {labels[pid]}'} if field=='candidate_id' else {}
            selected_values=column.multiselect(label,options,key=widget_key,**kwargs)
            if selected_values:
                rows=rows[rows[field].isin(selected_values)]
    st.caption('The evidence tier describes support for the recorded site or signature. Interpretation limits and sources are included in the exports.')
    tabs=st.tabs([label for label,_ in CANDIDATE_FEATURE_SECTIONS.values()],key=key+'_candidate_feature_tiers')
    for tab,(tier,(label,filename)) in zip(tabs,CANDIDATE_FEATURE_SECTIONS.items()):
        with tab:
            subset=rows[rows.evidence_tier.eq(tier)]
            if subset.empty:
                st.info('No records in this evidence tier match the selection.')
                continue
            st.caption(f'{len(subset):,} records across {subset.candidate_id.nunique():,} candidates')
            primary=['candidate_id','species','audited_family','motif','motif_sequence','start_aa','end_aa','probable_function']
            table(subset[primary].rename(columns={'candidate_id':'sequence_id','audited_family':'Family',
                'motif':'Motif or signature','motif_sequence':'Peptide','probable_function':'Probable function'}),clean=False)
            with st.expander('Molecular context, interpretation and sources'):
                supporting=['candidate_id','rule_id','start_aa','end_aa','motif_context','domain_context',
                            'ordered_signature_set','interpretation_limit','literature_url','evidence_source']
                detail=subset[supporting]
                table(detail.loc[:,detail.ne('').any()],clean=False)
            download(subset,'candidate_motif_'+filename+'.csv',f'Download {label.lower()} CSV')


def motif_workspace(sites,pool,key,protein=None):
    collections=['Specific evidence','General screen']
    if specific_files(ROOT,EVOLUTIONARY_REPORT):collections.insert(1,'Evolutionary variants')
    if compressed_path(ROOT/CANDIDATE_FEATURE_FILE).is_file():collections.insert(0,'Candidate motif and catalytic library')
    collection=st.radio('Motif library',collections,horizontal=True,key=key+'_library')
    if collection=='Candidate motif and catalytic library':
        candidate_feature_view(pool,key,protein)
        return
    if collection=='Evolutionary variants':
        rows=evolutionary_motifs(loaded_signature)
        evolutionary_motif_view(rows[rows.sequence_id.isin(pool.sequence_id)],key)
        return
    if collection=='General screen':
        inventory=general_inventory(ROOT)
        names=general_members(inventory,protein)
        if not names:
            st.info('No general motif workbook is indexed for this selection.')
            return
        book=st.selectbox('General motif workbook',names,key=key+'_book')
        sites=general_screen(loaded_signature,book,protein)
        sites=sites[sites.sequence_id.isin(pool.sequence_id)]
    motif_view(sites,key,general=collection=='General screen')

page=portal_navigation()
with st.container(key='atlas_portal_toolbar', horizontal=True, horizontal_alignment='right',
                  vertical_alignment='center', gap='small'):
    query=st.text_input('Search annotations',key='catalogue_query',label_visibility='collapsed',
                        placeholder='Search catalogue annotations',icon=':material/search:',
                        on_change=open_catalogue_search,width=315)
    filters=st.popover('Filters',icon=':material/filter_list:')
    settings=st.popover('Settings',icon=':material/settings:')

with filters:
    species_options=sorted(all_candidates.species.unique())
    st.session_state.setdefault('catalogue_species',species_options)
    species=st.multiselect('Species',species_options,key='catalogue_species')
    families=st.multiselect('Protein families',sorted(all_candidates.family.unique()),key='catalogue_families')
    classification='All'
    if page in (HYPOTHESIS_PAGE,'Interactions'):
        confidence_levels=candidate_confidence_levels(all_candidates)
        classification_bases=candidate_classification_bases(all_candidates)
        st.session_state.setdefault('network_confidence',list(DEFAULT_NETWORK_CONFIDENCE))
        confidence=st.multiselect('Classification',NETWORK_CONFIDENCE_LEVELS,
            key='network_confidence',help='Workbook classification confidence. Select Low or Unassigned to include those candidates.')
        basis_options=sorted(classification_bases.unique())
        if 'network_classification_basis' in st.session_state:
            st.session_state['network_classification_basis']=[
                basis for basis in st.session_state['network_classification_basis'] if basis in basis_options]
        bases=st.multiselect('Classification basis',basis_options,key='network_classification_basis',
            help='Filter by the workbook’s Classification_basis descriptions. Leave empty to include every basis.')
        st.caption('Species and protein family filters apply to the catalogue. Use the network workspace filters to refine the network display.')
    else:
        classification=st.selectbox('Classification',['All','Supported','Specific supported','Broad supported','Ambiguous','Provisional','Unassigned'],key='catalogue_classification')
with settings:
    figure_download_settings()
    auto_refresh=st.toggle('Automatically update inventory',value=True,key='atlas_auto_refresh',
        help='Checks deployed source files every 30 seconds, including candidate workbook content changes. Updates inventory, counts, profiles and derived networks. Turn off to pause background checks; opening/reloading the Atlas still reads current files.')
    if st.button('Reload source files'):st.cache_data.clear();st.rerun()
    watch_sources(loaded_signature,enabled=auto_refresh)
    if all_candidates.attrs.get('library_storage_error'):st.caption('Derived files are refreshed in memory; disk mirrors could not be saved on this host.')
    st.caption(f'{len(all_candidates):,} assignment records · {all_candidates.sequence_id.nunique():,} proteins · {all_candidates.species.nunique()} species · {all_candidates.family.nunique()} family labels')
selected=all_candidates[all_candidates.species.isin(species)].copy()
if families:selected=selected[selected.family.isin(families)]
if classification in {'Specific supported','Broad supported'}:
    selected=selected[selected.support_category.eq(classification.lower())]
elif classification!='All':selected=selected[selected.audit_classification.eq(classification)]
if query:selected=selected[selected.fillna('').astype(str).apply(lambda s:s.str.contains(query,case=False,regex=False)).any(axis=1)]
if page in (HYPOTHESIS_PAGE,'Interactions'):
    in_classification=confidence_levels.isin(confidence)
    if bases:in_classification&=classification_bases.isin(bases)
    network_candidates=all_candidates.loc[in_classification]
    filters.caption(f'{network_candidates.sequence_id.nunique():,} candidates match the network classification filters.')

if page=='Introduction':
    overview_dashboard(all_candidates,ROOT,app_url)
    @st.fragment
    def research_entry():
        # Reload the renderer alongside updates to the research brief.
        render = run_path(str(ATLAS_ROOT/'main/research_priorities.py'))['research_priorities_panel']
        render(all_candidates,app_url,ROOT/'notes/Target_prioritization.md',literature)
    research_entry()

    with st.expander('About the Schisto-Adhesome Atlas'):
        st.markdown(
            'The **Schisto-Adhesome Atlas** is an interactive platform for exploring adhesion-associated proteins '
            'across medically important *Schistosoma* species. It integrates protein annotations, orthology, '
            'phylogeny, conserved domains and motif exploration to reveal evolutionary relationships, '
            'parasite-specific features and potential functional interaction modules. By connecting comparative '
            'bioinformatics with experimental prioritization, the Atlas supports the discovery of candidate '
            'drug targets, vaccine antigens and biomarkers for schistosomiasis research.'
        )
        identity_banner()
    st.subheader('Atlas guides')
    entry_columns=st.columns(2)
    for column,(title,filename) in zip(entry_columns,[
        ('Read more: Schistosome adhesome interactor','README_schistosome_adhesome_interactive.md'),
        ('Read more: Schistosome adhesome simulator','README_adhesome_hypothesis_simulator.md'),
    ]):
        with column.expander(title,expanded=False):
            readme=ROOT/'notes'/filename
            if readme.exists():st.markdown(readme.read_text(encoding='utf-8'))
            else:st.info('To be updated when additional information is available.')
elif page==HYPOTHESIS_PAGE:
    st.header('Interactive integrin-adhesome hypothesis')
    st.caption('Explore candidate families, their recorded connections and evidence profiles, then inspect the linked downstream simulation.')
    include_unconnected=st.checkbox('Include unconnected families',key='map_include_unconnected',
                                    help='Load candidate profiles for families without recorded connections in the selected catalogue.')
    network_dir=consensus_root(ROOT)
    paths=[compressed_path(network_dir/name) for name in ['Schistosome_adhesome_interactive.html','Schistosome_adhesome_rebuilt.html']]
    path=next((source for source in paths if source.is_file()),None)
    in_scope=network_candidates[network_candidates.sequence_id.eq(requested_protein)]
    requested_rows=all_candidates.sequence_id.eq(requested_protein)
    if requested_rows.any() and in_scope.empty:
        requested_tier=confidence_levels[requested_rows].iloc[0]
        requested_basis=classification_bases[requested_rows].iloc[0]
        st.info(f'The requested candidate has {requested_tier} classification confidence and is outside the current selection.')
        def include_requested_candidate():
            st.session_state['network_confidence']=list(dict.fromkeys([*confidence,requested_tier]))
            if bases:st.session_state['network_classification_basis']=list(dict.fromkeys([*bases,requested_basis]))
            st.session_state['map_candidate']=requested_protein
        st.button('Include this candidate on the map',on_click=include_requested_candidate)
    if network_candidates.empty:
        st.info('No candidates match the selected classification and basis.')
    elif path:
        profile_scope=(loaded_signature,SCHEMA_VERSION,tuple(confidence),tuple(bases))
        requested_family=in_scope.family.iloc[0] if not in_scope.empty else ''
        html,labels,profiles,simulation=cached_hypothesis(profile_scope,path,include_unconnected,requested_family,
                                                          network_candidates,literature)
        if requested_protein in labels and st.session_state.get('map_requested_accession')!=requested_protein:
            st.session_state['map_candidate']=requested_protein
        st.session_state['map_requested_accession']=requested_protein
        choices=['']+sorted(labels)
        if st.session_state.get('map_candidate') not in choices:
            st.session_state['map_candidate']=''
        with st.expander('Locate a candidate by accession',expanded=False):
            focus=st.selectbox('Locate a candidate on the map',choices,key='map_candidate',
                format_func=lambda key:'Browse families and candidate profiles' if not key else key+' · '+labels[key],
                disabled=not labels)
        if not labels:
            st.info('No families have recorded connections in this selection. Include unconnected families to browse their profiles.')
        st.markdown('<span id="hypothesis-workspace"></span>',unsafe_allow_html=True)
        html=candidate_map_html(html,profiles,app_url=app_url,focus_candidate=focus,connected_only=not include_unconnected)
        html=html.replace('</head>','<style>svg text{fill:#000!important;font-family:Arial,sans-serif}</style></head>')
        if simulation:
            family_index=profiles['fields'].index('family')
            html=linked_explorer_html(html,simulation,{row[family_index] for row in profiles['candidates']})
        elif (network_dir/Path(SIMULATOR_FILE).name).exists():
            st.info('The simulator bundle needs an update. The candidate map and literature evidence are available below.')
        st.iframe(html,height=980)
        label='Download interactive map and linked simulator' if simulation else 'Download interactive map'
        st.download_button(label,html,'Schisto_Adhesome_interactive.html','text/html',on_click='ignore')
        st.caption('Select a family to see candidate annotations and recorded connections. Open a Protein dossier for the full domain, motif and orthology tables.')
    else:st.info('No interactive map is present in the current network library.')
    st.subheader('Build an evidence-stratified schistosome adhesome hypothesis')
    st.write('Use Interactions to choose species, grades and families, construct the orthogroup consensus graph, and download membership, reference-edge evidence, centrality and provenance.')

elif page=='Components':
    st.header('Components')
    st.caption('Choose a section below. Use Filters at the top to refine the catalogue by species, family or classification.')
    requested_family=st.query_params.get('family','')
    if requested_view=='Components' and requested_family and requested_family not in set(all_candidates.family):
        st.info('The requested family is unavailable in the current catalogue: '+requested_family)
    view=st.selectbox('Component section',['Summary statistics','Summary graphs','Comparative plots','Supported families by functional category','Candidate catalogue','Family assignment audit','Comparative lab','Candidate prioritization','Family literature evidence'],key='component_section')
    if view=='Supported families by functional category':functional_category_panel(selected)
    elif view=='Comparative plots':
        from comparative_plots import comparative_plots_panel
        comparative_plots_panel(selected,all_candidates,topology)
    elif view=='Family literature evidence':
        available=sorted(set(selected.family))
        if available:
            family=st.selectbox('Explore literature by family',available)
            evidence_panel(literature,family)
    elif view in ['Summary statistics','Summary graphs','Comparative lab']:
        component_summary_panel(selected,view)
    elif view=='Candidate prioritization':
        st.write('Rank candidates by the selection priority, grade or evidence scores recorded in the current library. Candidate records retain their domain architecture, topology, orthology and motif evidence.')
        selected=with_motif_context(selected,cached_motifs(loaded_signature,all_candidates))
        metrics=['total_score_0_10','domain_score_0_4','orthology_score_0_3','orthology_raw_score_0_3','motif_score_0_2','localization_score_0_1','Selection_priority','grade']
        metric=st.selectbox('Rank by',[name for name in metrics if name in selected])
        order={'Selection_priority':{'High':0,'Medium':1,'Low':2},'grade':{'A':0,'B':1,'C':2,'D':3}}
        ranked=(selected.sort_values(metric,key=lambda col:col.map(order[metric]))
                if metric in order else selected.sort_values(metric,ascending=False)).reset_index(drop=True)
        ranked.insert(0,'rank',range(1,len(ranked)+1))
        table(ranked);download(ranked,'candidate_prioritization.csv')
        if len(ranked):
            chosen=st.selectbox('Literature for a ranked candidate',ranked.sequence_id.unique())
            evidence_panel(literature,ranked.loc[ranked.sequence_id.eq(chosen),'family'].iloc[0],chosen)
    elif view=='Family assignment audit':
        audit,missing=family_audit_table(selected)
        if missing:st.caption('No additional information present in the current library for: '+', '.join(missing)+'.')
        table(audit);download(with_motif_context(selected,cached_motifs(loaded_signature,all_candidates)),'family_assignment_audit.csv')
    else:
        selected=with_motif_context(selected,cached_motifs(loaded_signature,all_candidates))
        table(selected);download(selected,'candidate_catalogue.csv')

elif page=='Interactions':
    st.header('Interactions')
    st.caption('Choose a network workspace, then select the visualization, centrality, clustering or evidence section. Each section uses the full page width.')
    workspace=st.selectbox('Network workspace',[
        'Evidence-weighted Schistosoma adhesome',
        'Curated orthogroup consensus',
        'STRING query & import',
        'Literature & mechanism evidence',
    ])
    if network_candidates.empty and workspace in ('Curated orthogroup consensus','Evidence-weighted Schistosoma adhesome'):
        st.info('No candidates match the selected classification and basis.')
    elif workspace=='Curated orthogroup consensus':consensus_panel(network_candidates,literature)
    elif workspace=='Evidence-weighted Schistosoma adhesome':
        from evidence_weighted import weighted_panel
        motifs=cached_motifs(loaded_signature,all_candidates)
        weighted_panel(ROOT,loaded_signature,all_candidates,motifs,app_url,visible_ids=set(network_candidates.sequence_id))
    elif workspace=='Literature & mechanism evidence':interaction_panel(literature,network_candidates)
    else:
        sequences,_=cached_sequences(loaded_signature)
        string_panel(network_candidates,sequences)

elif page=='Orthology':orthology_panel(all_candidates)
elif page=='Phylogeny':
    @st.fragment(run_every='30s')
    def live_phylogeny():phylogeny_panel(all_candidates,app_url)
    live_phylogeny()

elif page=='Motif explorer':
    motifs=cached_motifs(loaded_signature,all_candidates)
    motif_workspace(motifs[motifs.sequence_id.isin(selected.sequence_id)],selected,'motifs')
elif page=='Protein dossier':
    st.header('Protein dossier')
    if requested_view=='Protein dossier' and requested_protein and requested_protein not in set(all_candidates.sequence_id):
        st.info(f'{requested_protein} is unavailable in the current catalogue.')
    elif selected.empty and requested_protein not in set(all_candidates.sequence_id):st.info('No proteins match the catalogue filters.')
    else:
        dossier_pool=all_candidates if requested_protein in set(all_candidates.sequence_id) else selected
        if st.session_state.get('dossier_protein') not in set(dossier_pool.sequence_id):
            st.session_state['dossier_protein']=sorted(dossier_pool.sequence_id)[0]
        annotations=dossier_pool.set_index('sequence_id').display_annotation.to_dict()
        protein=st.selectbox('Protein',sorted(dossier_pool.sequence_id),key='dossier_protein',format_func=lambda p:p+' · '+annotations[p])
        motifs=cached_motifs(loaded_signature,all_candidates,protein)
        records=with_motif_context(dossier_pool[dossier_pool.sequence_id.eq(protein)],motifs);row=records.iloc[0]
        domains,direct=cached_dossier(loaded_signature,protein)
        st.link_button('Locate this candidate on the interactive hypothesis ↗',hypothesis_url(app_url,protein))
        st.subheader(row.display_annotation);st.caption(protein+' · '+row.species+' · catalogue family: '+row.family+' · catalogue grade '+row.grade)
        tabs=st.tabs(['Overview','Domains','Motif','Topology','Orthology','Sequence & SMART','Literature and biological evidence'],
                      key='dossier_explorers')
        with tabs[0]:
            overview=project_evidence(records)
            table(overview.T.reset_index().rename(columns={'index':'Field',records.index[0]:'Value'}),clean=False)
        with tabs[1]:
            st.write('Pfam: '+str(row.architecture));st.write('CDD: '+str(row.NCBI_CDD_architecture))
            architecture_view=consolidated_architecture_html(all_candidates,row)
            if architecture_view:
                st.subheader('Consolidated domain architecture')
                st.html(architecture_view)
            if len(domains):
                domain_plot=domains.assign(span=domains.end-domains.start+1,evalue=pd.to_numeric(domains.evalue,errors='coerce'))
                plotly_chart(px.bar(domain_plot,x='span',base='start',y='short_name',orientation='h',hover_data={'accession':True,'start':True,'end':True,'evalue':':.3e'},title='CDD domain architecture',labels={'span':'Residue position','short_name':'Domain','evalue':'E-value'}),width='stretch')
            table(domains)
            domain_export=domains.copy()
            domain_export['evalue']=domain_export.evalue.map(lambda value:'' if pd.isna(value) or value=='' else format(Decimal(str(value)),'e'))
            download(domain_export,'domains_'+protein+'.csv')
        with tabs[2]:motif_workspace(motifs[motifs.sequence_id.eq(protein)],records,'dossier_motifs',protein)
        with tabs[3]:
            table(topology[topology.protein_id.eq(protein)])
        with tabs[4]:
            table(direct)
            st.write('Orthogroup: '+row.orthogroup+' · '+row.orthology_scope)
            if row.get('Taxonomic_class'):
                st.write(f'**Taxonomic class** — {row.Taxonomic_class} · {row.Taxonomic_class_source}')
            if row.get('Orthogroup_taxonomic_class'):
                from research_priorities import target_url
                st.link_button('Explore this orthogroup’s taxonomic profile ↗',
                               target_url(app_url,'Orthology',orthogroup=row.orthogroup,workspace='profiles'))
            if phylogeny_links(loaded_signature,all_candidates).get(protein):
                from urllib.parse import urlencode,urlsplit,urlunsplit
                url=urlsplit(app_url)
                tree_url=urlunsplit((url.scheme,url.netloc,url.path,urlencode({'view':'Phylogeny','protein':protein}),''))
                st.link_button('Explore this candidate’s phylogeny ↗',tree_url)
        with tabs[5]:
            sequences,_=cached_sequences(loaded_signature,protein)
            sequence=sequences.get(protein,'')
            if sequence:st.code('>'+protein+'\n'+sequence);st.download_button('Download original sequence',fasta_export([protein],sequences),protein+'.faa')
            else:st.info('No original sequence is present in the current family FASTAs for this protein.')
            smart_panel(protein,records,sequence)
        with tabs[6]:
            evidence_panel(literature,row.family,protein)
            dated=cached_candidate_sheet(loaded_signature,'Direct_Smp_gene_evidence')
            if dated is not None:
                evidence=dated[dated.Library_protein_ID.eq(protein)]
                if not evidence.empty:table(evidence)
elif page=='Comments & feedback':feedback_panel()
elif page=='Source Library':
    st.header('Source Library')
    files=source_files();inventory=pd.DataFrame([{'file':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'format':p.suffix} for p in files])
    table(inventory);download(inventory,'source_library_inventory.csv')
    path=st.selectbox('Open a source file',files,format_func=lambda p:p.relative_to(ROOT).as_posix())
    from evidence_weighted import COMPARTMENT_INVENTORY, EDGE_FILE, NODE_FILE, cached_network, compartment_inventory
    current_weighted = path.parent==ROOT/WEIGHTED_LIBRARY and path.name in (NODE_FILE, EDGE_FILE, COMPARTMENT_INVENTORY)
    if not current_weighted:
        st.download_button('Download original file',path.read_bytes,path.name,on_click='ignore')
    if current_weighted:
        try:
            nodes, edges, _ = cached_network(ROOT, loaded_signature, all_candidates,
                                             cached_motifs(loaded_signature, all_candidates))
            frame = {NODE_FILE:nodes, EDGE_FILE:edges}.get(path.name)
            if frame is None:
                frame = compartment_inventory(nodes, edges)
        except (OSError, ValueError, KeyError) as error:
            st.info(f'Current catalogue view unavailable. {error}')
        else:
            st.caption('Current catalogue annotations joined to the scored network by protein ID. '
                       'Scored family and match flags record which assignments were evaluated.')
            st.download_button('Download reconciled table', frame.to_csv(index=False), 'current_'+path.name, 'text/csv')
            table(frame.head(500))
            st.caption('Preview: first 500 rows. The reconciled download contains the complete table.')
        with st.expander('File as stored in the library'):
            st.download_button('Download original file',path.read_bytes,path.name,on_click='ignore')
    elif path.suffix=='.xlsx':
        @st.cache_data(show_spinner=False,max_entries=8)
        def workbook_sheets(path,signature):
            with pd.ExcelFile(path) as workbook:return workbook.sheet_names
        @st.cache_data(show_spinner=False,max_entries=8)
        def worksheet(path,sheet,signature):
            return remove_absence_flags(pd.read_excel(path,sheet_name=sheet))
        sheets=workbook_sheets(path,loaded_signature);sheet=st.selectbox('Worksheet',sheets)
        table(worksheet(path,sheet,loaded_signature),compact=True)
        st.caption('The original download contains every worksheet and evidence field.')
    elif path.name.endswith(('.tsv','.csv','.tsv.gz','.csv.gz')):
        from consensus_library import consensus_paths
        bulky={'candidate_evidence_json','candidate_requirement_observations_json','species_pair_compatibility_json','source_contract_json'}
        usecols=(lambda column:column not in bulky) if path in consensus_paths(ROOT) else None
        frame=pd.read_csv(path,sep='\t' if '.tsv' in path.name else ',',nrows=500,usecols=usecols)
        table(remove_absence_flags(frame),compact=True);st.caption('Preview: first 500 rows. Download retains the complete original file and detailed assessments.')
    elif path.suffix in {'.zip','.gz','.png','.jpg','.jpeg','.svg'}:
        st.caption('Download this source to inspect its original contents.')
    else:st.code(path.read_text(encoding='utf-8',errors='replace')[:30000]);st.caption('Preview limited to 30,000 characters.')
    _,conflicts=cached_sequences(loaded_signature)
    if conflicts:st.warning(f'{len(conflicts)} sequence conflicts in family FASTAs.');table(pd.DataFrame(conflicts))
elif page=='Citations':
    registry_panel(literature)
    revised_references=cached_candidate_sheet(loaded_signature,'Schisto_specific_literature')
    if revised_references is not None:
        with st.expander('Studies in the revised candidate library'):table(revised_references)
    with st.expander('Atlas methods and citations'):
        st.markdown((ROOT/'notes/CITATIONS.md').read_text(encoding='utf-8'))

creator_credit()
