"""Taxonomic profiles from the orthology library and their candidate correspondence."""
from functools import lru_cache
from io import BytesIO
from pathlib import Path
from zipfile import BadZipFile

import pandas as pd

PROFILE_FILE = 'orthology/orthogroup_profile.xlsx'
PROFILE_REPORT = 'Taxonomic profiles'
PROFILE_CLASS = 'Taxonomic class'
CANDIDATE_CLASS = 'Taxonomic_class'
GROUP_CLASS = 'Orthogroup_taxonomic_class'
CLASS_SOURCE = 'Taxonomic_class_source'
SCHISTOSOMA_ONLY = 'Schistosoma-only'
PLATYHELMINTHES_ONLY = 'Platyhelminthes-only'
MIXED_RESTRICTION = 'Both restricted classes'
OTHER_TAXA = 'Other or unrecorded classes'
RESTRICTION_COLORS = {SCHISTOSOMA_ONLY:'#a81f65',PLATYHELMINTHES_ONLY:'#00736d',MIXED_RESTRICTION:'#654298'}
TAXON_COLORS = {**RESTRICTION_COLORS,OTHER_TAXA:'#747d89'}


@lru_cache(maxsize=2)
def _read_profiles(content):
    profiles=pd.read_excel(BytesIO(content),sheet_name='Orthogroup profiles',keep_default_na=False)
    fields={'Orthogroup',PROFILE_CLASS,'All candidates','Assigned candidates'}
    if missing:=fields-set(profiles):
        raise ValueError('Orthogroup profile fields missing: '+', '.join(sorted(missing)))
    for field in ('Orthogroup',PROFILE_CLASS):
        profiles[field]=profiles[field].astype(str).str.strip()
    profiles=profiles.loc[profiles.Orthogroup.ne('')].drop_duplicates().reset_index(drop=True)
    if profiles.Orthogroup.duplicated().any():
        raise ValueError('Orthogroup profiles contain conflicting rows for the same orthogroup ID.')
    return profiles


def load_profiles(root):
    path=Path(root)/PROFILE_FILE
    return _read_profiles(path.read_bytes()).copy() if path.is_file() else pd.DataFrame(columns=['Orthogroup',PROFILE_CLASS])


def annotate_taxonomy(candidates, profiles):
    explicit=candidates.get(CANDIDATE_CLASS,pd.Series('',index=candidates.index)).fillna('').astype(str).str.strip()
    grouped=candidates.orthogroup.map(profiles.set_index('Orthogroup')[PROFILE_CLASS]).fillna('')
    source=pd.Series('',index=candidates.index).mask(grouped.ne(''),'Orthogroup profile')
    return candidates.assign(**{CANDIDATE_CLASS:explicit.where(explicit.ne(''),grouped),GROUP_CLASS:grouped,
                               CLASS_SOURCE:source.mask(explicit.ne(''),'Candidate workbook')})


def restriction_class(value):
    label=str(value).strip().casefold().replace('_',' ').replace('–',' ').replace('—',' ').replace('-',' ')
    label=' '.join(label.split())
    if label in {'schistosoma only','schistosoma restricted'}:return SCHISTOSOMA_ONLY
    if label in {'platyhelminthes only','platyhelminthes restricted'}:return PLATYHELMINTHES_ONLY
    return OTHER_TAXA


def combined_restriction(classes):
    values=set(classes)-{OTHER_TAXA}
    if len(values)>1:return MIXED_RESTRICTION
    return next(iter(values),OTHER_TAXA)


def profile_panel(candidates, root):
    import streamlit as st
    from functional_categories import supported_mask
    from orthogroup_statistics import SPECIES_FULL, related_candidates
    from research_priorities import target_url

    try:profiles=load_profiles(root)
    except (OSError,ValueError,BadZipFile) as error:
        st.info(f'The taxonomic profile workbook needs review. {error}');return
    if profiles.empty:
        st.info('No orthogroup taxonomic profile is present in the current library.');return
    st.caption('Taxonomic classes describe representation across the sampled taxa. Current Atlas counts are linked by exact orthogroup ID.')
    reported_taxa=profiles.columns[profiles.columns.get_loc('Assigned candidates')+1:]
    current=candidates.groupby('orthogroup')
    profiles['Current Atlas candidates']=profiles.Orthogroup.map(current.sequence_id.nunique()).fillna(0).astype(int)
    supported=candidates[supported_mask(candidates)].groupby('orthogroup').sequence_id.nunique()
    profiles['Current supported copies']=profiles.Orthogroup.map(supported).fillna(0).astype(int)
    profiles['Current Atlas family labels']=profiles.Orthogroup.map(current.family.agg(
        lambda names:'; '.join(sorted(set(names.dropna())-{''})))).fillna('')
    left,right=st.columns(2)
    classes=left.multiselect('Orthogroup taxonomic class',sorted(set(profiles[PROFILE_CLASS])-{''}),key='og_profile_classes')
    query=right.text_input('Find an orthogroup or family',key='og_profile_query').strip()
    selected=profiles
    if classes:selected=selected[selected[PROFILE_CLASS].isin(classes)]
    if query:
        fields=['Orthogroup',PROFILE_CLASS,'Current Atlas family labels',*[field for field in ('Family labels','Tiers') if field in selected]]
        selected=selected[selected[fields].astype(str).apply(lambda values:values.str.contains(query,case=False,regex=False)).any(axis=1)]
    st.caption(f'{len(selected):,} of {len(profiles):,} profiled orthogroups')
    if selected.empty:return
    fields=['Orthogroup',PROFILE_CLASS,'Current Atlas family labels','Current Atlas candidates','Current supported copies',
            'All candidates','Assigned candidates']
    ids=selected.Orthogroup.tolist()
    focus_key='og_profile_focus';table_key='og_profile_table'
    if st.session_state.get(focus_key) not in ids:st.session_state[focus_key]=ids[0]
    def select_row():
        rows=st.session_state.get(table_key,{}).get('selection',{}).get('rows',[])
        if rows and 0<=rows[-1]<len(ids):st.session_state[focus_key]=ids[rows[-1]]
    st.dataframe(selected[fields],hide_index=True,width='stretch',height=365,key=table_key,
                 on_select=select_row,selection_mode='single-row',
                 column_config={'All candidates':'Reported candidates','Assigned candidates':'Reported assigned candidates'})
    group=st.selectbox('Inspect taxonomic profile',ids,key=focus_key)
    row=selected.set_index('Orthogroup').loc[group]
    st.subheader(group+' · '+str(row[PROFILE_CLASS]))
    if row.get('Family labels') and row['Family labels']!=row['Current Atlas family labels']:
        st.caption('Family labels in the profile workbook: '+row['Family labels'])
    taxa=[taxon for taxon in SPECIES_FULL.values() if taxon in row]
    refs=[taxon for taxon in reported_taxa if taxon not in taxa]
    left,right=st.columns(2)
    left.dataframe(pd.DataFrame({'Schistosoma species':taxa,'Reported copies':row[taxa].tolist()}),hide_index=True,width='stretch')
    right.dataframe(pd.DataFrame({'Reference taxon':refs,'Reported representation':row[refs].tolist()}),hide_index=True,width='stretch')
    base=st.context.url or ''
    linked=related_candidates(candidates,group,base)
    if not linked.empty:
        columns=[field for field in ['sequence_id','species','candidate_annotation',CANDIDATE_CLASS,CLASS_SOURCE,'Protein dossier'] if field in linked]
        st.dataframe(linked[columns],hide_index=True,width='stretch',column_config={
            'Protein dossier':st.column_config.LinkColumn(display_text='Open dossier ↗')})
        st.link_button('Explore orthogroup statistics ↗',target_url(base,'Orthology',orthogroup=group))
    st.download_button('Download filtered taxonomic profiles',selected.to_csv(sep='\t',index=False),
                       'orthogroup_taxonomic_profiles.tsv','text/tab-separated-values')
