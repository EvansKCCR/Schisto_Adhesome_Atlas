"""Curated metazoan evidence projected onto current candidate orthogroups."""
import hashlib
import json
from itertools import product
import pandas as pd
import plotly.express as px
import streamlit as st
from data import ROOT
from atlas_paths import WEIGHTED_LIBRARY,candidate_workbook,compressed_path,consensus_root
from figure_exports import plotly_chart
from reconstruction import topology,network_matrices
from consensus_view import annotate_weighted_edge_classes,build_view_model,consensus_network_html,layout_table,layout_signature
from topological_clustering import clustering_panel
from library_refresh import reference_family_edges,family_key
from functional_categories import CATALOGUE_GRADES,CURATED_CLASSIFICATION,assigned_context,supported_mask
from consensus_library import curated_available,consensus_signature,consensus_paths,reconcile_consensus,compact_edges
from evidence_display import project_evidence

NET=consensus_root(ROOT)
PROJECTION_VERSION='consensus-projection-6'

def _join_values(values):
    return ' | '.join(sorted(set(values.dropna().astype(str)) - {''}))


def catalogue_nodes(candidates):
    members=candidates[candidates.orthogroup.str.fullmatch(r'OG\d+',na=False)].copy()
    nodes=members.groupby('orthogroup').agg(Family=('family',_join_values),species=('species',_join_values),
      member_count=('sequence_id','nunique'),species_count=('species','nunique'),
      member_ids=('sequence_id',_join_values),annotation=('candidate_annotation',_join_values),layer=('module',_join_values),
      grades=('grade',_join_values)).reset_index().rename(columns={'orthogroup':'identifier'})
    nodes['node']=nodes.identifier
    # Keep all node members; transfer family edges only through supported identities.
    eligible=members[supported_mask(members)].copy()
    for label,field in {'Supported protein names':'candidate_annotation',
                        **{label:field for field,label in CURATED_CLASSIFICATION.items()}}.items():
        if field in eligible:
            value=assigned_context(eligible[field]).replace('',pd.NA)
            nodes[label]=nodes.identifier.map(value.groupby(eligible.orthogroup).agg(_join_values)).fillna('')
    nodes['Supported members']=nodes.identifier.map(eligible.groupby('orthogroup').sequence_id.nunique()).fillna(0).astype(int)
    return nodes,members,eligible


def build_consensus(candidates,reference=None,*,root=ROOT,include_all=False):
    nodes,members,eligible=catalogue_nodes(candidates)
    if reference is None and curated_available(root):
        return reconcile_consensus(root,nodes,members,include_all=include_all)
    reference=reference_family_edges(root) if reference is None else reference.copy()
    eligible['_family_key']=eligible.family.map(family_key)
    eligible=eligible[~eligible._family_key.isin(['','unassigned','unresolved','unknown'])]
    membership={(key,group):frame for (key,group),frame in eligible.groupby(['_family_key','orthogroup'])}
    mapping=eligible.groupby('_family_key').orthogroup.agg(lambda values:sorted(set(values))).to_dict()
    records=[]
    for row in reference.to_dict('records'):
        source_key,target_key=family_key(row['family_A']),family_key(row['family_B'])
        if source_key==target_key:continue
        for left,right in product(mapping.get(source_key,[]),mapping.get(target_key,[])):
            if left==right: continue
            source=membership[(source_key,left)];target=membership[(target_key,right)]
            shared=sorted(set(source.species.dropna())&set(target.species.dropna()))
            if not shared:continue
            source=source[source.species.isin(shared)];target=target[target.species.isin(shared)]
            a,b=sorted([left,right])
            first,second=(source,target) if a==left else (target,source)
            records.append(dict(node1_string_id=a,node2_string_id=b,source_family=_join_values(first.family),target_family=_join_values(second.family),
              reference_source_family=row['family_A'] if a==left else row['family_B'],
              reference_target_family=row['family_B'] if a==left else row['family_A'],
              shared_species=' | '.join(shared),shared_species_count=len(shared),
              evidence='Metazoan reference family projection',relation=row['interaction_types'],effects=row['effects'],
              reference_pairs=row['human_reference_pairs'],reference_rows=row['original_rows'],PMIDs=row['PMIDs'],
              sources=row['data_sources'],reference_symbols=row['human_symbol_pairs'],source_candidates=_join_values(first.sequence_id),target_candidates=_join_values(second.sequence_id),
              source_protein_names=_join_values(first.candidate_annotation),target_protein_names=_join_values(second.candidate_annotation)))
    edges=pd.DataFrame(records,columns=['node1_string_id','node2_string_id','source_family','target_family',
        'reference_source_family','reference_target_family','shared_species','shared_species_count',
        'evidence','relation','effects','reference_pairs','reference_rows','PMIDs','sources','reference_symbols','source_candidates','target_candidates',
        'source_protein_names','target_protein_names']).drop_duplicates()
    return nodes,edges,members

def consensus_panel(candidates,literature=None):
    st.subheader('Orthogroup consensus adhesome network')
    try:curated=curated_available(ROOT)
    except (OSError,ValueError) as error:
        st.info(f'The consensus library needs readable node and edge tables. {error}');return
    if curated:st.write('The audited consensus library evaluates candidate pairs within each species, retaining mechanism, endpoint requirements, compatibility and reference evidence. Current catalogue filters determine which assessed pairs appear.')
    else:st.write('Curated metazoan reference interactions are projected through the family crosswalk onto supported orthogroup members in shared species.')
    a,b=st.columns(2)
    grades=a.multiselect('Network candidate grades',CATALOGUE_GRADES,default=CATALOGUE_GRADES,help='Ungraded records have no workbook grade. Curated pair assessments determine eligibility where available.')
    species=b.multiselect('Network species',sorted(candidates.species.unique()),default=sorted(candidates.species.unique()))
    selected=candidates[candidates.grade.isin(grades)&candidates.species.isin(species)]
    families=st.multiselect('Network families',sorted(selected.family.unique()))
    if families: selected=selected[selected.family.isin(families)]
    missing_groups=int((~selected.orthogroup.str.fullmatch(r'OG\d+',na=False)).sum())
    if missing_groups:st.caption(f'{missing_groups:,} selected catalogue records have no assigned orthogroup. They remain available in Components and Protein dossier; no artificial orthogroup nodes are created.')
    include_all=False
    if curated:
        include_all=st.selectbox('Consensus edge scope',['Default eligible pairs','All curated reference hypotheses'])=='All curated reference hypotheses'
    signature=tuple((p.name,p.stat().st_mtime_ns,p.stat().st_size) for p in NET.glob('*.csv'))+consensus_signature(ROOT)
    @st.cache_data(show_spinner=False,max_entries=2)
    def cached_projection(rows,signature,projection_version,include_all): return build_consensus(rows,include_all=include_all)
    try:nodes,edges,members=cached_projection(selected,signature,PROJECTION_VERSION,include_all)
    except (OSError,ValueError,KeyError) as error:
        st.info(f'The curated consensus library needs reconciliation. {error}');return
    if nodes.empty: st.info('No orthogroup members match these filters.'); return
    selected_node_count=len(nodes)
    selected_member_count=members.sequence_id.nunique()
    st.caption(f'{selected_node_count:,} orthogroups and {selected_member_count:,} candidate proteins match the catalogue and network filters.')
    focus=st.selectbox('Orthogroup neighborhood',['All orthogroups']+sorted(nodes.identifier))
    if focus!='All orthogroups':
        pairs=edges[edges.node1_string_id.eq(focus)|edges.node2_string_id.eq(focus)]
        ids={focus}|set(pairs.node1_string_id)|set(pairs.node2_string_id)
        nodes=nodes[nodes.identifier.isin(ids)]
        edges=edges[edges.node1_string_id.isin(ids)&edges.node2_string_id.isin(ids)]
    if st.checkbox('Hide unconnected consensus nodes',value=curated,key='consensus_hide_unconnected'):
        connected_ids=set(edges.node1_string_id)|set(edges.node2_string_id)
        if focus!='All orthogroups':connected_ids.add(focus)
        nodes=nodes[nodes.identifier.isin(connected_ids)]
    if nodes.empty: st.info('No connected orthogroups in this selection.'); return
    @st.cache_data(show_spinner=False,max_entries=8)
    def measured(nodes,edges): return topology(nodes,edges)
    compact_nodes=nodes.drop(columns=['candidate_evidence_json','membership_audit_json','source_contract_json'],errors='ignore')
    metrics,graph=measured(compact_nodes,edges[['node1_string_id','node2_string_id']])
    for col,label,value in zip(st.columns(4),['Orthogroups','Candidate proteins','Projected pairs','Communities'],[len(nodes),members[members.orthogroup.isin(nodes.identifier)].sequence_id.nunique(),graph.number_of_edges(),metrics.community.nunique()]): col.metric(label,value)
    connected=sum(degree>0 for _,degree in graph.degree())
    st.caption(f'{connected:,} connected orthogroups · {len(nodes)-connected:,} unconnected orthogroups. All selected grades contribute to node membership.')
    if curated:st.caption(f'{int(edges.default_network_eligible.sum()):,} displayed orthogroup pairs retain eligible assessed candidate pairs. Other curated hypotheses are available through Consensus edge scope.')
    section=st.selectbox('Network analysis section',['Interactive network','Centrality & matrices','Topological clustering','Evidence & downloads'])
    if section=='Interactive network':
        graph_members=members[members.orthogroup.isin(nodes.identifier)]
        @st.cache_data(show_spinner='Organizing annotation-informed network regions…',max_entries=8)
        def presentation(metrics,edges,members,rules_signature):return build_view_model(metrics,edges,members)
        model=presentation(metrics,compact_edges(edges),graph_members,layout_signature())
        from evidence_weighted import EDGE_FILE,read_evidence_csv
        weighted_path=compressed_path(ROOT/WEIGHTED_LIBRARY/EDGE_FILE)
        if weighted_path.is_file():
            try:
                annotate_weighted_edge_classes(model,read_evidence_csv(weighted_path))
            except (OSError,ValueError,KeyError):
                st.caption('Weighted evidence classifications are unavailable from the current edge report.')
        from literature import browser_evidence,references_for_pmids,projected_interaction_id
        model['literature']=browser_evidence(literature,graph_members)
        if literature:
            for row in model['evidence']:
                row['reference_ids']=references_for_pmids(literature,str(row.get('PMIDs','')).split('; '))
                row['interaction_id']=projected_interaction_id(row['reference_source_family'],row['reference_target_family'])
        html=consensus_network_html(model,st.context.url or '')
        st.iframe(html,height=1200)
        st.caption(f'Use Visible regions to show only the conceptual regions you want to explore. The display controls apply to the interactive view of these {len(metrics):,} orthogroups and {graph.number_of_edges():,} projected pairs. Centrality, clustering and evidence downloads use the full filtered network.')
        a,b,c=st.columns(3)
        a.download_button('Download interactive consensus HTML',html,'orthogroup_consensus_interactive.html','text/html')
        b.download_button('Download spatial annotation & coordinates',layout_table(model).to_csv(index=False),'orthogroup_spatial_layouts.csv','text/csv')
        c.download_button('Download layout annotation rules',json.dumps({'rule_version':model['rule_version'],'graph_sha256':model['graph_sha256'],'rules':model['rules']},indent=2),'orthogroup_layout_rules.json','application/json')
    if section=='Centrality & matrices':
        st.caption('Unweighted undirected topology of the filtered projected graph. Reference evidence row counts are not binding affinities. Closeness uses the disconnected-graph correction; betweenness measures shortest-path brokerage. Centrality supports prioritization and does not establish essentiality.')
        st.dataframe(metrics.sort_values('betweenness',ascending=False),hide_index=True,width='stretch')
        metric=st.selectbox('Rank orthogroups by',['betweenness','closeness','degree','clustering_coefficient','k_core'])
        plotly_chart(px.bar(metrics.nlargest(25,metric),x='identifier',y=metric,color='Family'),width='stretch')
        chosen=st.multiselect('Matrix orthogroups (up to 60)',sorted(graph),default=list(metrics.nlargest(12,'degree').identifier),max_selections=60)
        if chosen:
            distance,adjacency=network_matrices(graph,chosen)
            plotly_chart(px.imshow(adjacency,aspect='auto',title='Adjacency matrix'),width='stretch')
            st.dataframe(distance,width='stretch');st.caption('Shortest-path distances use the full filtered graph; unreachable pairs are blank.')
            st.download_button('Download distances CSV',distance.to_csv(),'orthogroup_distances.csv')
    if section=='Topological clustering': clustering_panel(graph,metrics,'curated_clusters','Orthogroup consensus')
    if section=='Evidence & downloads':
        st.dataframe(project_evidence(edges.drop(columns=['candidate_requirement_observations_json','species_pair_compatibility_json','source_contract_json'],errors='ignore'),compact=True),width='stretch',hide_index=True)
        if curated:
            import gzip
            st.download_button('Download complete scoped orthogroup node evidence',lambda:gzip.compress(nodes.to_csv(sep='\t',index=False).encode('utf-8'),mtime=0),
                               'orthogroup_node_evidence.tsv.gz','application/gzip',on_click='ignore')
        for label,frame,name in [('Orthogroup centrality',metrics,'orthogroup_centrality.csv'),('Projected reference evidence',edges,'orthogroup_reference_edges.csv'),('Candidate membership',members[members.orthogroup.isin(nodes.identifier)],'orthogroup_members.csv')]:st.download_button('Download '+label,frame.to_csv(index=False),name)
        files=[NET/'Schistosome_human_reference_family_edges.csv',NET/'Schistosome_human_gene_family_crosswalk.csv',NET/'interactions.csv',candidate_workbook(ROOT)]
        if curated:files.extend(consensus_paths(ROOT))
        st.download_button('Download projection provenance',json.dumps({'model':'Curated orthogroup candidate-pair assessments' if curated else 'Metazoan family projection onto current orthogroups',
            'projection_version':PROJECTION_VERSION,'edge_rule':('Audited candidate-pair eligibility scoped to current catalogue' if curated else 'Audited specific or broad support at both ends in a shared species; no self-loops'),
            'include_all_curated_hypotheses':include_all,
            'grades':grades,'species':species,'families':families,'inputs':{p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in files}},indent=2),'consensus_provenance.json')
