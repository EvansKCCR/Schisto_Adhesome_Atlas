"""Orthology explorer driven by the active candidate reports."""
import pandas as pd
import plotly.express as px
import streamlit as st
from data import ROOT
from figure_exports import plotly_chart
from atlas_paths import compressed_path
from orthogroup_profile import PROFILE_REPORT, CANDIDATE_CLASS

def orthology_panel(candidates):
    st.header('Orthology')
    notice=st.session_state.get('orthology_route_notice','') if st.query_params.get('view')=='Orthology' else ''
    if notice:
        st.info(notice)
        return
    from orthogroup_dashboard import statistics_panel,reset_filters,PREFIX
    from orthogroup_variation import REPORT_VARIATION
    statistics_folder=ROOT/'orthology'
    groups=set(candidates.orthogroup.fillna('').str.strip())-{''}
    route_group=st.session_state.get('orthology_route_group')
    if route_group:
        workspace=st.query_params.get('workspace','')
        if workspace=='profiles':
            st.session_state['og_statistics_report']=PROFILE_REPORT
            st.session_state['og_profile_focus']=route_group
            st.session_state['og_profile_classes']=[]
            st.session_state['og_profile_query']=''
            st.session_state['orthology_workspace']='Orthogroup Statistics & Explorer'
            st.session_state.pop('orthology_route_group',None)
        elif route_group in groups and workspace!='references':
            st.session_state['og_statistics_report']=REPORT_VARIATION
            st.session_state['og_variation_focus']=route_group
            for name in ['species','families','coverage']:st.session_state['og_variation_'+name]=[]
            st.session_state['og_variation_scope']='All orthogroups';st.session_state['og_variation_query']=''
            reset_filters();st.session_state[PREFIX+'focus']=route_group
            st.session_state['orthology_workspace']='Orthogroup Statistics & Explorer'
            st.session_state.pop('orthology_route_group',None)
        else:st.session_state['orthology_workspace']='Candidate & reference orthologues'
    options=['Orthogroup Statistics & Explorer','Candidate & reference orthologues']
    workspace=st.selectbox('Orthology workspace',options,index=0 if groups else 1,key='orthology_workspace')
    if workspace==options[0]:statistics_panel(candidates,statistics_folder)
    else:candidate_reports_panel(candidates)


def candidate_reports_panel(candidates):
    st.subheader('Candidate & reference orthologues')
    folders=sorted(p.parent for p in (ROOT/'orthology').rglob('candidate_report.tsv'))
    if not folders: st.info('No orthology report is present in the current library.');return
    route_group=st.session_state.pop('orthology_route_group',None)
    if route_group:
        for folder in folders:
            hog_file=folder/'candidate_HOGs.tsv'
            if hog_file.exists() and route_group in set(pd.read_csv(hog_file,sep='\t',usecols=['Orthogroup']).Orthogroup):
                st.session_state['orthology_collection']=folder;break
        st.session_state.pop('orthology_species',None)
    folder=st.selectbox('Orthology collection',folders,format_func=lambda p:p.name,key='orthology_collection')
    signature=tuple((p.name,p.stat().st_mtime_ns,p.stat().st_size) for p in folder.glob('*') if p.is_file())
    @st.cache_data(show_spinner=False)
    def read(folder,signature):
        return tuple(pd.read_csv(compressed_path(folder/name),sep='\t',dtype=str).fillna('') for name in ['candidate_report.tsv','candidate_HOGs.tsv','direct_orthologues.tsv'])
    report,hogs,direct=read(folder,signature)
    annotations=candidates.drop_duplicates('sequence_id').set_index('sequence_id')
    report=report[report.candidate_id.isin(annotations.index)].copy()
    for field in ['family','species','candidate_annotation','grade','assignment_confidence','family_support_level',
                  'annotation_notes','Adhesome_tier','Primary_functional_branch','Specific_module_or_role','Classification_confidence',CANDIDATE_CLASS]:
        if field not in annotations:continue
        report[field]=report.candidate_id.map(annotations[field])
    refs=sorted(direct.reference_species.unique())
    st.caption(f'{candidates.species.nunique()} candidate species and {len(refs)} reference taxa in the direct-orthologue report. The orthogroup table separates current catalogue matches from the original run membership and copy counts.')
    a,b=st.columns(2)
    species=a.multiselect('Orthology species',sorted(report.species.unique()),default=sorted(report.species.unique()),key='orthology_species')
    families=b.multiselect('Orthology families',sorted(report.family.unique()),key='orthology_families')
    query=st.text_input('Find a candidate, orthogroup or reference protein',key='orthology_query')
    selected=report[report.species.isin(species)]
    if families:selected=selected[selected.family.isin(families)]
    if query:selected=selected[selected.astype(str).apply(lambda col:col.str.contains(query,case=False,regex=False)).any(axis=1)]
    if selected.empty:st.info('No candidate assignments match this orthogroup or the selected orthology filters in the current library.')
    groups=hogs[hogs.Orthogroup.isin(set(selected.Orthogroup)-{''})].copy()
    active_members=(selected.groupby('Orthogroup').candidate_id
                    .agg(lambda ids:', '.join(sorted(set(ids)))))
    groups.insert(1,'Current candidate IDs',groups.Orthogroup.map(active_members))
    direct=direct[direct.candidate_id.isin(selected.candidate_id)]
    for col,label,value in zip(st.columns(4),['Candidates','Orthogroups','Reference taxa','Relationship records'],[selected.candidate_id.nunique(),groups.Orthogroup.nunique(),direct.reference_species.nunique(),len(direct)]): col.metric(label,value)
    tabs=st.tabs(['Overview','Candidate assignments','Orthogroup members','Direct orthologues'],key='orthologue_explorers')
    with tabs[0]:
        if len(selected):plotly_chart(px.bar(selected.groupby(['species','HOG_status']).size().reset_index(name='Candidates'),x='species',y='Candidates',color='HOG_status'),width='stretch')
        st.dataframe(pd.DataFrame({'Reference taxon':refs}),hide_index=True,width='stretch')
        numeric=[col for col in hogs if col not in ['Orthogroup','Matched_candidates']]
        display=groups.head(40).copy()
        if not display.empty:
            counts=display.set_index('Orthogroup')[numeric].map(lambda value:len([v for v in str(value).split(',') if v.strip()]))
            plotly_chart(px.imshow(counts,aspect='auto',title='Orthogroup member counts · first 40 selected groups'),width='stretch')
    for tab,frame,name in [(tabs[1],selected,'candidate_assignments'),(tabs[2],groups,'orthogroup_members'),(tabs[3],direct,'direct_orthologues')]:
        with tab:
            st.dataframe(frame,width='stretch',hide_index=True)
            st.download_button('Download '+name.replace('_',' '),frame.to_csv(index=False),name+'.csv')
