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
from functional_categories import CURATED_CLASSIFICATION,assigned_context,supported_mask

NET=consensus_root(ROOT)
PROJECTION_VERSION='consensus-projection-5'

def build_consensus(candidates,reference=None):
    reference=reference_family_edges(ROOT) if reference is None else reference.copy()
    members=candidates[candidates.orthogroup.str.fullmatch(r'OG\d+',na=False)].copy()
    join=lambda values:' | '.join(sorted(set(values.dropna().astype(str))-{''}))
    nodes=members.groupby('orthogroup').agg(Family=('family',join),species=('species',join),
      member_count=('sequence_id','nunique'),species_count=('species','nunique'),
      member_ids=('sequence_id',join),annotation=('candidate_annotation',join),layer=('module',join),
      grades=('grade',join)).reset_index().rename(columns={'orthogroup':'identifier'})
    nodes['node']=nodes.identifier
    # Keep all node members; transfer family edges only through supported identities.
    eligible=members[supported_mask(members)].copy()
    for label,field in {'Supported protein names':'candidate_annotation',
                        **{label:field for field,label in CURATED_CLASSIFICATION.items()}}.items():
        if field in eligible:
            value=assigned_context(eligible[field]).replace('',pd.NA)
            nodes[label]=nodes.identifier.map(value.groupby(eligible.orthogroup).agg(join)).fillna('')
    nodes['Supported members']=nodes.identifier.map(eligible.groupby('orthogroup').sequence_id.nunique()).fillna(0).astype(int)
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
            records.append(dict(node1_string_id=a,node2_string_id=b,source_family=join(first.family),target_family=join(second.family),
              reference_source_family=row['family_A'] if a==left else row['family_B'],
              reference_target_family=row['family_B'] if a==left else row['family_A'],
              shared_species=' | '.join(shared),shared_species_count=len(shared),
              evidence='Metazoan reference family projection',relation=row['interaction_types'],effects=row['effects'],
              reference_pairs=row['human_reference_pairs'],reference_rows=row['original_rows'],PMIDs=row['PMIDs'],
              sources=row['data_sources'],reference_symbols=row['human_symbol_pairs'],source_candidates=join(first.sequence_id),target_candidates=join(second.sequence_id),
              source_protein_names=join(first.candidate_annotation),target_protein_names=join(second.candidate_annotation)))
    edges=pd.DataFrame(records,columns=['node1_string_id','node2_string_id','source_family','target_family',
        'reference_source_family','reference_target_family','shared_species','shared_species_count',
        'evidence','relation','effects','reference_pairs','reference_rows','PMIDs','sources','reference_symbols','source_candidates','target_candidates',
        'source_protein_names','target_protein_names']).drop_duplicates()
    return nodes,edges,members

def consensus_panel(candidates,literature=None):
    st.subheader('Orthogroup consensus adhesome network')
    st.write('Curated metazoan adhesome interactions are projected through the family crosswalk onto orthogroups in the active catalogue. Edges require specific or broad supported family identities at both ends in at least one shared species. All candidate memberships and original grades remain available. Each edge retains its supporting candidate IDs, shared species, reference families, symbols, interaction types, effects, sources and PMIDs.')
    a,b=st.columns(2)
    grades=a.multiselect('Network candidate grades',['A','B','C','D'],default=['A','B','C','D'],help='Grades are independent of family identity support. All selected profiles remain visible; only specific/broad supported family identities transfer reference edges.')
    species=b.multiselect('Network species',sorted(candidates.species.unique()),default=sorted(candidates.species.unique()))
    selected=candidates[candidates.grade.isin(grades)&candidates.species.isin(species)]
    families=st.multiselect('Network families',sorted(selected.family.unique()))
    if families: selected=selected[selected.family.isin(families)]
    missing_groups=int((~selected.orthogroup.str.fullmatch(r'OG\d+',na=False)).sum())
    if missing_groups:st.caption(f'{missing_groups:,} selected catalogue records have no assigned orthogroup. They remain available in Components and Protein dossier; no artificial orthogroup nodes are created.')
    signature=tuple((p.name,p.stat().st_mtime_ns,p.stat().st_size) for p in NET.glob('*.csv'))
    @st.cache_data(show_spinner=False,max_entries=8)
    def cached_projection(rows,signature,projection_version): return build_consensus(rows)
    nodes,edges,members=cached_projection(selected,signature,PROJECTION_VERSION)
    if nodes.empty: st.info('No orthogroup members match these filters.'); return
    focus=st.selectbox('Orthogroup neighborhood',['All orthogroups']+sorted(nodes.identifier))
    if focus!='All orthogroups':
        pairs=edges[edges.node1_string_id.eq(focus)|edges.node2_string_id.eq(focus)]
        ids={focus}|set(pairs.node1_string_id)|set(pairs.node2_string_id)
        nodes=nodes[nodes.identifier.isin(ids)]
        edges=edges[edges.node1_string_id.isin(ids)&edges.node2_string_id.isin(ids)]
    if st.checkbox('Hide unconnected consensus nodes',value=False):
        nodes=nodes[nodes.identifier.isin(set(edges.node1_string_id)|set(edges.node2_string_id))]
    if nodes.empty: st.info('No connected orthogroups in this selection.'); return
    @st.cache_data(show_spinner=False,max_entries=8)
    def measured(nodes,edges): return topology(nodes,edges)
    metrics,graph=measured(nodes,edges)
    for col,label,value in zip(st.columns(4),['Orthogroups','Candidate proteins','Projected pairs','Communities'],[len(nodes),members[members.orthogroup.isin(nodes.identifier)].sequence_id.nunique(),graph.number_of_edges(),metrics.community.nunique()]): col.metric(label,value)
    connected=sum(degree>0 for _,degree in graph.degree())
    st.caption(f'{connected:,} connected orthogroups · {len(nodes)-connected:,} unconnected orthogroups. All selected grades contribute to node membership. Specific or broad family support determines reference-family transfer.')
    section=st.selectbox('Network analysis section',['Interactive network','Centrality & matrices','Topological clustering','Evidence & downloads'])
    if section=='Interactive network':
        @st.cache_data(show_spinner='Organizing annotation-informed network regions…',max_entries=8)
        def presentation(metrics,edges,members,rules_signature):return build_view_model(metrics,edges,members)
        model=presentation(metrics,edges,members,layout_signature())
        from evidence_weighted import EDGE_FILE,read_evidence_csv
        weighted_path=compressed_path(ROOT/WEIGHTED_LIBRARY/EDGE_FILE)
        if weighted_path.is_file():
            try:
                annotate_weighted_edge_classes(model,read_evidence_csv(weighted_path))
            except (OSError,ValueError,KeyError):
                st.caption('Weighted evidence classifications are unavailable from the current edge report.')
        from literature import browser_evidence,references_for_pmids,projected_interaction_id
        model['literature']=browser_evidence(literature,members)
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
        st.dataframe(edges,width='stretch',hide_index=True)
        for label,frame,name in [('Orthogroup centrality',metrics,'orthogroup_centrality.csv'),('Projected reference evidence',edges,'orthogroup_reference_edges.csv'),('Candidate membership',members[members.orthogroup.isin(nodes.identifier)],'orthogroup_members.csv')]:st.download_button('Download '+label,frame.to_csv(index=False),name)
        files=[NET/'Schistosome_human_reference_family_edges.csv',NET/'Schistosome_human_gene_family_crosswalk.csv',NET/'interactions.csv',candidate_workbook(ROOT)]
        st.download_button('Download projection provenance',json.dumps({'model':'Metazoan family projection onto current orthogroups',
            'projection_version':PROJECTION_VERSION,'edge_rule':'Audited specific or broad support at both ends in a shared species; no self-loops',
            'grades':grades,'species':species,'families':families,'inputs':{p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in files}},indent=2),'consensus_provenance.json')
