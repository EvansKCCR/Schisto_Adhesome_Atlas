"""Candidate-level network from the curated node, edge and motif evidence tables."""

from html import escape
import json
from pathlib import Path

import networkx as nx
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from atlas_paths import WEIGHTED_LIBRARY,compressed_path
from candidate_profiles import atlas_url
from figure_exports import plotly_chart
from evidence_display import project_evidence
from functional_categories import CURATED_CLASSIFICATION
from orthogroup_profile import (CANDIDATE_CLASS, CLASS_SOURCE, GROUP_CLASS, OTHER_TAXA, PROFILE_CLASS,
    TAXON_COLORS, combined_restriction, restriction_class)
from library_refresh import family_key
from weighted_blueprint import (BRANCH_GROUPS,PHENOTYPE_LAYER,ROLE_GROUPS,EDGE_COLORS,EDGE_CLASS_MODE,
    EDGE_SCORE_COLOR,EDGE_SCORE_WIDTH,add_support_colorbar,support_color,blueprint_figure,parse_blueprint)

NODE_FILE = 'weighted_node_library.csv'
EDGE_FILE = 'weighted_edge_library.csv'
FEATURE_FILE = 'edge_feature_evidence.csv'
COMPARTMENT_INVENTORY = 'compartment_family_inventory.csv'
SOURCE, TARGET = 'Source_protein_id', 'Target_protein_id'
WEIGHT = 'Edge_floor_estimate_0_100'
NODE_FLOOR = 'Current_evidence_floor_75'
OBSERVED_SCORE = 'Observed_node_score_0_100'
NODE_SCORE = 'Atlas_node_score_0_100'
EDGE_SCORE = 'Atlas_edge_score_0_100'
NODE_COVERAGE = 'Atlas_node_assessment_coverage'
EDGE_COVERAGE = 'Atlas_endpoint_coverage'
NODE_SUPPORT = 'Atlas_node_observed_support_0_100'
EDGE_SUPPORT = 'Atlas_edge_observed_support_0_100'
CURRENT_NODE_SCORE = 'node_score_0_100'
CURRENT_NODE_COVERAGE = 'node_score_coverage_0_1'
CURRENT_EDGE_SCORE = 'endpoint_support_score_0_100'
CURRENT_EDGE_COVERAGE = 'endpoint_support_coverage_0_1'
PAIR_SCORE = 'pair_specific_support_score_0_100'
PAIR_STATUS = 'pair_evidence_status'
CURRENT_FEATURE_SCORE = 'feature_support_0_1'
CURRENT_NODE_FIELDS = (CURRENT_NODE_SCORE,CURRENT_NODE_COVERAGE,'architecture_points_40',
                       'functional_domain_points_35','sequence_motif_points_25','expected_modules',
                       'detected_motif_rule_ids','observed_motif_loci','context_supported_locus_count',
                       'sequence_prescreen_locus_count','verified_motif_records','motif_export_coverage',
                       'Node_claim_status')
CURRENT_EDGE_FIELDS = (CURRENT_EDGE_SCORE,CURRENT_EDGE_COVERAGE,PAIR_SCORE,PAIR_STATUS,
                       'Current_pair_evidence_state','Interface_resolution')
CURRENT_FEATURE_FIELDS = ('feature_state',CURRENT_FEATURE_SCORE,'motif_requirement_state',
                          'context_supported_site_count','prescreen_site_count','conflicting_site_count',
                          'topology_state','topology_observation','Observation','motif_loci')
FRE_NODE_SCORE = 'FRE_family_specific_normalized_score'
FRE_NODE_COVERAGE = 'FRE_family_specific_assessment_coverage'
FRE_NODE_SUPPORT = 'FRE_family_specific_observed_support'
FRE_EDGE_SCORE = 'FRE_endpoint_normalized_support'
FRE_EDGE_COVERAGE = 'FRE_endpoint_coverage'
FRE_EDGE_SUPPORT = 'FRE_endpoint_observed_support'
FRE_FEATURE_SUPPORT = 'FRE_observed_support'
FRE_NODE_FIELDS = (FRE_NODE_SCORE,FRE_NODE_COVERAGE,FRE_NODE_SUPPORT,'FRE_family_config_id',
                   'FRE_expected_modules','FRE_assessed_requirement_count','FRE_configured_requirement_count',
                   'FRE_context_supported_locus_count','FRE_claim_status','FRE_score_version')
FRE_EDGE_FIELDS = (FRE_EDGE_SCORE,FRE_EDGE_COVERAGE,FRE_EDGE_SUPPORT,'FRE_endpoint_assessed',
                   'FRE_endpoint_requirements','FRE_pair_specific_support','FRE_pair_coverage',
                   'FRE_pair_resolution','FRE_claim_status','FRE_score_version')
NETWORK_CLASSES = ('E1','E2','E3')
EVIDENCE_CLASSES = (*NETWORK_CLASSES,'E4')
INTERFACE_RULE_FIELDS = ('supported','partial_domain','no_qualifying_pattern','not_evaluated')

# Rule IDs used to cross-reference older edge reports without interface rule columns.
REQUIREMENTS = {
    'ET001': ('ITGA_FG_GAP ITGA_TM', 'ITGB_BETA_I ITGB_TM_TAIL'),
    'ET002': ('ITGB_NPXY_PROX ITGB_TM_TAIL', 'TLN_FERM_F3'),
    'ET003': ('ITGB_NXXY_DIST ITGB_TM_TAIL', 'KINDLIN_FERM'),
    'ET004': ('TLN_VBS', 'VCL_HEAD'),
    'ET005': ('VCL_TAIL_ACTIN', 'ACTIN_FOLD'),
    'ET006': ('ACTN_CH1_CH2', 'ACTIN_FOLD'),
    'ET007': ('ILK_ANK', 'PINCH_LIM1'),
    'ET008': ('ILK_PSEUDOK', 'PARVIN_CH2'),
    'ET009': ('PINCH_LIM4', 'NCK_SH3_3'),
    'ET010': ('ITGB_TM_TAIL', 'ILK_ANK'),
    'ET011': ('ITGB_SYK_SITE', 'SYK_SH2_TANDEM'),
    'ET012': ('FAK_AUTOPHOS', 'SRC_SH2'),
    'ET013': ('FAK_FAT', 'PAX_LD PAX_LIM'),
    'ET014': ('PAX_Y', 'SRC_KIN'),
    'ET015': ('PAX_LD', 'VCL_HEAD'),
    'ET016': ('PAX_LD4', 'GIT_PAX_BD'),
    'ET017': ('GIT_SHD', 'PIX_GIT_BD'),
    'ET018': ('DOCK_DHR2', 'RHO_GTPASE'),
    'ET019': ('PIX_DH_PH', 'RHO_GTPASE'),
    'ET020': ('RHO_RHOA', 'ROCK_RBD'),
    'ET021': ('ROCK_KIN', ''),
    'ET022': ('COFILIN_ADFH', 'ACTIN_FOLD'),
    'ET023': ('CORT_NTA_DDW', 'ARP2_ARP3'),
    'ET024': ('CORT_NTA_DDW', 'ARP2_ARP3'),
    'ET025': ('WASP_VCA', 'ARP2_ARP3'),
    'ET026': ('WASP_VCA', 'ARP2_ARP3'),
    'ET027': ('VASP_EVH2', 'ACTIN_FOLD'),
    'ET028': ('PIPK_KIN', 'TLN_PIP2'),
    'ET029': ('PI3K_P110', 'AKT_PH'),
    'ET032': ('RAS_GTPASE', 'RAF_RBD'),
    'ET033': ('RAF_KIN', 'ERK_KIN'),
    'ET034': ('CALPAIN_CYS', 'TLN_CALPAIN'),
    'ET035': ('TENSIN_PTB', 'ITGB_TM_TAIL'),
    'ET036': ('SRCIN1_PRO', 'SRC_SH3'),
}

LAYERS = {
    'Extracellular interface': 'ADAM COLLAGEN_IV LAMININ_CHAIN LAMININ_ALPHA LAMININ_BETA ECM_MATRIX',
    'Adhesion receptors': 'ITGA ITGB',
    'Strict core adhesome': 'TLN TLN_PARTIAL KINDLIN VCL PAX_CAND PAXILLIN FAK SRC SYK ILK PINCH PARVIN',
    'Core-supporting actin module': 'ACTN VASP COFILIN PROFILIN ACTIN MYOII MYO_UNCONV CORTACTIN ARP2 ARP3 ARPC2 WASP F_ACTIN ACTOMYOSIN',
    'Structural adhesome': 'ZASP_LIKE',
    'Expanded regulatory module': 'NCK GRB2 SOS SHC PI3K PI3K_II PIPK GIT PIX_PARTIAL DOCK SRCIN1 RHO_FAMILY RAS ROCK PAK TENSIN CALPAIN PIP2_LIPID PIP3_LIPID PI4P_LIPID DAG_LIPID IP3_METABOLITE',
    'Specialized downstream branches': 'AKT ERK RAF RAB5 RAB11 TUBULIN',
    'Cellular outputs / phenotypes': '',
}
ROLE_LAYER = {role: layer for layer, roles in LAYERS.items() for role in roles.split()}
TIER_LAYER = {'Adhesome-associated extracellular remodelers':'Extracellular interface',
              'Specialized downstream branch':'Specialized downstream branches',
              **{layer:layer for layer in LAYERS}}
COLORS = ['#94672b','#26779b','#6238a1','#20816b','#b85e48','#ad3879','#526ca0','#555e68']
ROLE_LABELS = {'ZASP_LIKE':'ZASP52-like','SOS':'SOS-like','GRB2':'Grb2','SHC':'Shc'}


def role_label(role, members):
    if role in ROLE_LABELS:return ROLE_LABELS[role]
    if role.startswith('CURATED_FAMILY:'):return role.partition(':')[2]
    if not protein_mask(members).any():return str(members.protein_name.iloc[0])
    return role.replace('_',' ')


def motif_trace(motifs, protein, requirement):
    subset = motifs.get(protein)
    return ' | '.join(
        f'{rule}: ' + (' / '.join(sorted(subset.get(rule, ()))) if subset and rule in subset else 'unassessed')
        for rule in requirement.split()
    ) or 'No specific rule mapped'


def node_score_scale(nodes):
    if CURRENT_NODE_SCORE in nodes:return CURRENT_NODE_SCORE,100
    if FRE_NODE_SCORE in nodes:return FRE_NODE_SCORE,100
    if NODE_SCORE in nodes:return NODE_SCORE,100
    return (OBSERVED_SCORE,100) if OBSERVED_SCORE in nodes else (NODE_FLOOR,75)


def edge_score_scale(edges):
    if CURRENT_EDGE_SCORE in edges:return CURRENT_EDGE_SCORE,100
    if FRE_EDGE_SCORE in edges:return FRE_EDGE_SCORE,1
    return (EDGE_SCORE,100) if EDGE_SCORE in edges else (WEIGHT,100)


def ordered_evidence(frame, fields):
    columns = [name for name in fields if name in frame]
    return frame.loc[:, columns + frame.columns.difference(columns,sort=False).tolist()]


def read_evidence_csv(path):
    path=compressed_path(path)
    try:
        return pd.read_csv(path,encoding='utf-8-sig',keep_default_na=False)
    except UnicodeDecodeError:
        # Excel's Windows CSV export may use Windows-1252 for punctuation.
        return pd.read_csv(path,encoding='cp1252',keep_default_na=False)


def validate_score_columns(frame,scales):
    for field,ceiling in scales.items():
        if field not in frame:continue
        values=frame[field]
        defined=values.notna()&values.astype(str).str.strip().ne('')
        numeric=pd.to_numeric(values,errors='coerce')
        if (defined&~numeric.between(0,ceiling)).any():
            raise ValueError(f'{field} contains a value outside its 0–{ceiling} scale.')
        frame[field]=numeric


def protein_mask(nodes):
    return nodes['Node_type'].eq('protein') if 'Node_type' in nodes else pd.Series(True,index=nodes.index)


def classification_scope(nodes,edges,visible_ids):
    if visible_ids is None:return nodes,edges
    retained=set(nodes.loc[protein_mask(nodes)&nodes.protein_id.isin(visible_ids),'protein_id'])
    allowed=retained|set(nodes.loc[~protein_mask(nodes),'protein_id'])
    possible=edges[edges[SOURCE].isin(allowed)&edges[TARGET].isin(allowed)]
    graph=nx.from_pandas_edgelist(possible,SOURCE,TARGET)
    for group in nx.connected_components(graph):
        if group&retained:retained.update(group)
    return nodes[nodes.protein_id.isin(retained)],possible[possible[SOURCE].isin(retained)&possible[TARGET].isin(retained)]


def build_weighted_network(root, candidates, motifs):
    folder = Path(root) / WEIGHTED_LIBRARY
    nodes = read_evidence_csv(folder / NODE_FILE)
    edges = read_evidence_csv(folder / EDGE_FILE)
    if nodes.protein_id.duplicated().any() or edges.Edge_ID.duplicated().any():
        raise ValueError('Weighted source tables require unique candidate and edge IDs.')
    validate_score_columns(nodes,{'Architecture_points_40':40,'Functional_domain_points_35':35,
        NODE_FLOOR:75,'Potential_score_after_sequence_check_100':100,OBSERVED_SCORE:100,
        'Atlas_architecture_points_40':40,'Atlas_domain_points_35':35,'Atlas_sequence_points_25':25,
        NODE_SCORE:100,NODE_SUPPORT:100,NODE_COVERAGE:1,
        FRE_NODE_SCORE:100,FRE_NODE_SUPPORT:100,FRE_NODE_COVERAGE:1,
        CURRENT_NODE_SCORE:100,CURRENT_NODE_COVERAGE:1,'architecture_points_40':40,
        'functional_domain_points_35':35,'sequence_motif_points_25':25})
    validate_score_columns(edges,{WEIGHT:100,EDGE_SCORE:100,EDGE_SUPPORT:100,EDGE_COVERAGE:1,
        FRE_EDGE_SCORE:1,FRE_EDGE_COVERAGE:1,FRE_EDGE_SUPPORT:1,'FRE_pair_coverage':1,
        'FRE_pair_specific_support':1,CURRENT_EDGE_SCORE:100,CURRENT_EDGE_COVERAGE:1,PAIR_SCORE:100})
    catalogue = candidates.drop_duplicates('sequence_id').set_index('sequence_id')
    missing = set(nodes.loc[protein_mask(nodes),'protein_id']) - set(catalogue.index)
    endpoints = set(edges[SOURCE]) | set(edges[TARGET])
    if endpoints - set(nodes.protein_id):
        raise ValueError('Weighted edge IDs do not resolve to the scored node table.')
    stale_edges=edges[SOURCE].isin(missing)|edges[TARGET].isin(missing)
    nodes=nodes[~nodes.protein_id.isin(missing)].copy()
    edges=edges[~stale_edges].copy()
    nodes.attrs.update(stale_nodes=len(missing),stale_edges=int(stale_edges.sum()))
    nodes['Scored family'] = nodes.get('Scored family',nodes.putative_audited_family)
    proteins=protein_mask(nodes)
    nodes['Catalogue family matches scored family'] = ~proteins | nodes['Scored family'].map(family_key).eq(
        nodes.protein_id.map(catalogue.family).map(family_key))
    mismatched = set(nodes.loc[~nodes['Catalogue family matches scored family'],'protein_id'])
    edges['Catalogue families match scored pair'] = ~edges[SOURCE].isin(mismatched)&~edges[TARGET].isin(mismatched)
    if 'Final_conservation_selection' not in catalogue:
        nodes=nodes.drop(columns='Current_final_selection',errors='ignore')
    for col, field in [('Species','species'),('Orthogroup','orthogroup'),('putative_audited_family','family'),
                       ('protein_name','candidate_annotation'),('Review_status','Review_status'),
                       ('Length_aa','length'),('Current_adhesome_tier','Adhesome_tier'),
                       ('Current_final_selection','Final_conservation_selection'),('Library_grade','grade'),
                       ('Library_assignment_confidence','assignment_confidence'),
                       ('Family support','support_category'),(PROFILE_CLASS,CANDIDATE_CLASS),
                       ('Taxonomic class source',CLASS_SOURCE),('Orthogroup taxonomic class',GROUP_CLASS),
                       *[(label,field) for field,label in CURATED_CLASSIFICATION.items() if field!='Adhesome_tier']]:
        if field in catalogue:nodes[col] = nodes.protein_id.map(catalogue[field]).where(proteins,nodes.get(col,''))
    if 'Length_aa' in nodes:nodes['Length_aa']=pd.to_numeric(nodes.Length_aa,errors='coerce')
    node_species=nodes.set_index('protein_id').Species
    if any(not edges[endpoint].map(node_species).eq(edges.Species).all() for endpoint in (SOURCE,TARGET)):
        raise ValueError('Weighted edge species do not match their endpoints.')
    for field in ('architecture','NCBI_CDD_architecture','DeepLoc_2.1','DeepTMHMM','SignalP.v6.0',
                  'Schisto_literature_evidence_class','Schisto_literature_evidence_interpretation',
                  'Schisto_literature_source_URLs'):
        if field in catalogue:
            nodes[field] = nodes.protein_id.map(catalogue[field])
    for prefix, column in [('Source',SOURCE),('Target',TARGET)]:
        scored=f'Scored {prefix.lower()} family'
        edges[scored]=edges.get(scored,edges.get(f'{prefix}_family',''))
        for suffix, field in [('protein_name','candidate_annotation'),('family','family'),('orthogroup','orthogroup'),
                              ('classification_confidence','Classification_confidence'),('functional_module','Specific_module_or_role'),
                              ('family_support','support_category'),('taxonomic_class',CANDIDATE_CLASS)]:
            if field in catalogue:
                name=f'{prefix}_{suffix}'
                edges[name]=edges[column].map(catalogue[field]).where(edges[column].isin(catalogue.index),edges.get(name,''))
    tier=nodes.get('Current_adhesome_tier',pd.Series('',index=nodes.index))
    nodes['Blueprint layer'] = nodes.Network_role.map(ROLE_LAYER).fillna(tier.map(TIER_LAYER)).fillna('Specialized downstream branches')
    evidence = motifs[motifs.sequence_id.isin(nodes.protein_id)].copy()
    rules = {}
    for (protein,rule), group in evidence.groupby(['sequence_id','rule_id']):
        rules.setdefault(protein,{})[rule] = set(group.evaluation_status+' / '+group.context_status)
    nodes['Specific rule count'] = nodes.protein_id.map(lambda pid:len(rules.get(pid,{})))
    nodes['Specific rule evidence'] = nodes.protein_id.map(
        lambda pid:motif_trace(rules,pid,' '.join(sorted(rules[pid]))) if pid in rules else '')
    edges['Evidence class'] = edges.Edge_confidence.str.split(':',n=1).str[0].str.strip()
    for index,(side,column) in enumerate([('Source',SOURCE),('Target',TARGET)]):
        reported = [f'{side}_interface_rules_{name}' for name in INTERFACE_RULE_FIELDS]
        available = [name for name in reported if name in edges]
        if available:
            requirements = [' '.join(dict.fromkeys(' '.join(row).replace(';',' ').split()))
                            for row in edges[available].itertuples(index=False,name=None)]
        else:
            requirements = edges.Template_ID.map(lambda template:REQUIREMENTS.get(template,('',''))[index])
        edges[f'{side} rule trace'] = [
            motif_trace(rules,protein,requirement) for protein,requirement in zip(edges[column],requirements)]

    from phylogeny_view import candidate_tree_index
    tree_index = candidate_tree_index(root,catalogue.reset_index())
    nodes['Phylogenetic tree matches'] = nodes.protein_id.map(lambda pid:' | '.join(tree_index.get(pid,())))
    for side,column in [('Source',SOURCE),('Target',TARGET)]:
        edges[f'{side} phylogenetic trees'] = edges[column].map(lambda pid:' | '.join(tree_index.get(pid,())))
    if (folder/FEATURE_FILE).is_file() and CURRENT_EDGE_SCORE in edges:
        features=validate_feature_records(read_evidence_csv(folder/FEATURE_FILE),read_evidence_csv(folder/EDGE_FILE))
        edges=compare_feature_ledger(edges,features)
    return nodes,edges,evidence


def graph_metrics(nodes, edges):
    graph = nx.DiGraph()
    graph.add_nodes_from(nodes.protein_id)
    score,ceiling=edge_score_scale(edges)
    for source, target, weight in edges[[SOURCE,TARGET,score]].itertuples(index=False,name=None):
        if source != target:
            previous=graph.get_edge_data(source,target,{}).get('weight')
            weight=100*float(weight)/ceiling if pd.notna(weight) and weight!='' else None
            assessed=[value for value in (weight,previous) if value is not None]
            graph.add_edge(source,target,weight=max(assessed) if assessed else None)
    undirected = graph.to_undirected()
    communities = list(nx.community.greedy_modularity_communities(undirected)) if graph.number_of_edges() else [{n} for n in graph]
    module = {node:i for i,community in enumerate(communities,1) for node in community}
    def strengths(incident):
        for node in graph:
            links=list(incident(node,data='weight'))
            scores=[weight for _,_,weight in links if weight is not None]
            yield sum(scores) if scores or not links else None
    return pd.DataFrame({
        'protein_id':list(graph),'in_degree':dict(graph.in_degree()).values(),
        'out_degree':dict(graph.out_degree()).values(),'weighted_in_strength':list(strengths(graph.in_edges)),
        'weighted_out_strength':list(strengths(graph.out_edges)),
        'betweenness':list(nx.betweenness_centrality(graph).values()),
        'closeness_out':list(nx.closeness_centrality(graph.reverse(copy=False)).values()),
        'community_undirected':[module[node] for node in graph],
    })


def network_plot(nodes,edges,focus,*,taxonomic=False,edge_mode=EDGE_CLASS_MODE):
    fig = go.Figure()
    score_column,ceiling = node_score_scale(nodes)
    edge_score,edge_ceiling=edge_score_scale(edges)
    family_scoring=score_column==FRE_NODE_SCORE
    current_scoring=score_column==CURRENT_NODE_SCORE
    coverage_column={CURRENT_NODE_SCORE:CURRENT_NODE_COVERAGE,FRE_NODE_SCORE:FRE_NODE_COVERAGE}.get(score_column,NODE_COVERAGE)
    support_column=None if current_scoring else FRE_NODE_SUPPORT if family_scoring else NODE_SUPPORT
    positions = {}
    for level,layer in enumerate(LAYERS,1):
        group = nodes[nodes['Blueprint layer'].eq(layer)].sort_values(['Network_role','protein_id'])
        if group.empty:
            continue
        for i,pid in enumerate(group.protein_id,1):
            positions[pid] = (i/(len(group)+1),-level)
    neighbors = {focus} | set(edges.loc[edges[SOURCE].eq(focus),TARGET]) | set(edges.loc[edges[TARGET].eq(focus),SOURCE])
    edge_group='Evidence class'
    if taxonomic:
        classes=nodes.set_index('protein_id').get(PROFILE_CLASS,pd.Series(dtype=str)).map(restriction_class)
        edge_group='Endpoint restriction'
        edges=edges.assign(**{edge_group:[combined_restriction((classes.get(a,OTHER_TAXA),classes.get(b,OTHER_TAXA)))
                                          for a,b in zip(edges[SOURCE],edges[TARGET])]})
    score_style=edge_mode in (EDGE_SCORE_COLOR,EDGE_SCORE_WIDTH) and CURRENT_EDGE_SCORE in edges
    color_scores=score_style and edge_mode==EDGE_SCORE_COLOR
    # Plotly assigns line styles by trace. Group score styles in 5-point increments.
    if score_style:
        buckets=(edges[CURRENT_EDGE_SCORE]/5).round()*5
        edges=edges.assign(_score_bucket=buckets.fillna(-1))
        groups=edges.groupby([edge_group,'_score_bucket'],sort=False)
    else:
        groups=(((kind,-1),group) for kind,group in edges.groupby(edge_group))
    legend_classes=set()
    for (kind,bucket),group in groups:
        xs,ys=[],[]
        color=TAXON_COLORS[kind] if taxonomic else EDGE_COLORS.get(kind,'#777')
        if color_scores:color=support_color(None if bucket<0 else float(bucket))
        width=2.2 if taxonomic and kind!=OTHER_TAXA else 1.3
        if score_style and not color_scores:width=.8 if bucket<0 else 1+3*bucket/100
        dash='dot' if score_style and bucket<0 else 'solid'
        for a,b,weight in group[[SOURCE,TARGET,edge_score]].itertuples(index=False,name=None):
            x,y=positions[a]; tx,ty=positions[b]
            xs.extend([x,tx,None]);ys.extend([y,ty,None])
            if focus in (a,b) and a!=b:
                arrow_width=width if score_style else 1+100*float(weight)/(45*edge_ceiling) if pd.notna(weight) and weight!='' else 1
                fig.add_annotation(x=tx,y=ty,ax=x,ay=y,xref='x',yref='y',axref='x',ayref='y',
                                   text='',showarrow=True,arrowhead=2,arrowcolor=color,arrowwidth=arrow_width,
                                   standoff=7,startstandoff=6)
        fig.add_trace(go.Scatter(x=xs,y=ys,mode='lines',name=kind,legendgroup=kind,
                                 showlegend=not taxonomic and not color_scores and kind not in legend_classes,
                                 line={'width':width,'color':color,'dash':dash},
                                 opacity=.28 if focus else .78 if taxonomic and kind!=OTHER_TAXA else .55,hoverinfo='skip'))
        legend_classes.add(kind)
    if color_scores:add_support_colorbar(fig)
    for level,layer in enumerate(LAYERS,1):
        group = nodes[nodes['Blueprint layer'].eq(layer)]
        if group.empty:
            continue
        coords = [positions[pid] for pid in group.protein_id]
        hover_columns=group.reindex(columns=['protein_name','protein_id','Orthogroup',PROFILE_CLASS,'Node_type',
                                            score_column,coverage_column,support_column])
        labels=[]
        for name,pid,orthogroup,taxon,kind,score,coverage,support in hover_columns.itertuples(index=False,name=None):
            fields=[escape(str(value)) for value in (name,pid,orthogroup,taxon) if pd.notna(value) and value!='']
            if pd.notna(kind) and kind!='protein':fields.append(escape(kind.replace('_',' ').capitalize())+' · pathway context')
            elif pd.isna(score) or score=='':fields.append('Score unavailable')
            else:
                title={CURRENT_NODE_SCORE:'Node evidence score',FRE_NODE_SCORE:'Family-specific score',NODE_SCORE:'Atlas score'}.get(score_column,'Historical score')
                fields.append(f'{title} {float(score):g}/{ceiling}')
            if pd.notna(coverage):fields.append(f'Assessment coverage {coverage:.1%}')
            if pd.notna(support):fields.append(f'Observed support {support:g}' if family_scoring else f'Observed support {support:g}/100')
            labels.append('<br>'.join(fields))
        node_color=[TAXON_COLORS[classes.get(pid,OTHER_TAXA)] for pid in group.protein_id] if taxonomic else COLORS[level-1]
        scores=pd.to_numeric(group[score_column],errors='coerce')
        fig.add_trace(go.Scatter(x=[p[0] for p in coords],y=[p[1] for p in coords],name=layer,showlegend=not taxonomic,
            mode='markers',text=labels,hovertemplate='%{text}<extra></extra>',customdata=group.protein_id,
            marker={'color':node_color,'size':[17 if pid==focus else 9+6.25*score/ceiling if pd.notna(score) else 8
                     for pid,score in zip(group.protein_id,scores)],
                    'symbol':['circle' if protein else 'diamond-open' for protein in protein_mask(group)],
                    'opacity':[1 if not focus or pid in neighbors else .32 for pid in group.protein_id],
                    'line':{'color':'white','width':1.2}}))
    if taxonomic:
        for name,color in TAXON_COLORS.items():
            fig.add_trace(go.Scatter(x=[None],y=[None],mode='lines+markers',showlegend=True,name=name,
                                     line={'color':color},marker={'color':color,'size':9},hoverinfo='skip'))
    fig.update_layout(height=610,font_color='#000',plot_bgcolor='#fff',dragmode='pan',
                      xaxis={'visible':False,'range':[0,1]},yaxis={'tickvals':[-i for i in range(1,9)],
                      'ticktext':list(LAYERS),'range':[-8.5,-.5],'gridcolor':'#e7e6ef'},
                      margin={'t':16,'b':20,'r':20},legend={'orientation':'h','y':-.02,
                      **({'itemclick':False,'itemdoubleclick':False} if taxonomic else {})})
    return fig


@st.cache_data(show_spinner='Matching the weighted network to current evidence…',max_entries=2)
def cached_network(root,signature,_candidates,_motifs):
    return build_weighted_network(root,_candidates,_motifs)


@st.cache_data(show_spinner=False,max_entries=2)
def feature_evidence(root,signature):
    folder=Path(root)/WEIGHTED_LIBRARY
    if not (folder/FEATURE_FILE).is_file():return pd.DataFrame()
    return validate_feature_records(read_evidence_csv(folder/FEATURE_FILE),read_evidence_csv(folder/EDGE_FILE))


def validate_feature_records(frame,edges):
    edges=edges.set_index('Edge_ID')
    if not frame.Edge_ID.isin(edges.index).all() or frame.duplicated(['Edge_ID','Endpoint','protein_id','Requirement']).any():
        raise ValueError('The feature table must have unique requirements linked to known edges.')
    if not frame.Endpoint.isin(['A','B','PAIR']).all() or not frame.Edge_ID.map(edges.Template_ID).eq(frame.Template_ID).all():
        raise ValueError('Feature endpoints or interaction template identifiers disagree with the edge library.')
    for endpoint,field in (('A',SOURCE),('B',TARGET)):
        rows=frame[frame.Endpoint.eq(endpoint)]
        if not rows.Edge_ID.map(edges[field]).eq(rows.protein_id).all():
            raise ValueError(f'Feature records for endpoint {endpoint} do not match the edge table.')
    validate_score_columns(frame,{'Atlas_feature_support_0_1':1,FRE_FEATURE_SUPPORT:1,CURRENT_FEATURE_SCORE:1})
    return frame


def compare_feature_ledger(edges,features):
    """Retain updated scores and compare them with the separate feature ledger."""
    import numpy as np
    if CURRENT_FEATURE_SCORE not in features or CURRENT_EDGE_SCORE not in edges:return edges
    endpoint=features[features.Endpoint.isin(['A','B'])].groupby('Edge_ID')[CURRENT_FEATURE_SCORE].agg(['mean','count','size'])
    result=edges.copy()
    result['Feature ledger endpoint score']=result.Edge_ID.map(endpoint['mean']*100)
    result['Feature ledger endpoint coverage']=result.Edge_ID.map(endpoint['count']/endpoint['size'])
    score=pd.to_numeric(result[CURRENT_EDGE_SCORE],errors='coerce');prior=result['Feature ledger endpoint score']
    coverage=pd.to_numeric(result[CURRENT_EDGE_COVERAGE],errors='coerce');prior_coverage=result['Feature ledger endpoint coverage']
    comparable=score.notna()&prior.notna()
    score_match=np.isclose(score,prior,atol=.01,equal_nan=True)
    coverage_match=np.isclose(coverage,prior_coverage,atol=.00001,equal_nan=True)
    result['Feature ledger comparison']=np.where(comparable&~score_match,'Updated score differs from feature ledger',
        np.where(~coverage_match,'Assessment coverage differs',np.where(comparable,'Score agrees','Unassessed')))
    return result


def feature_motif_loci(features):
    """Expand the reconciled coordinate records for the selected interaction."""
    rows=[]
    for endpoint,protein,requirement,raw in features[['Endpoint','protein_id','Requirement','motif_loci']].itertuples(index=False,name=None):
        if not raw:continue
        for locus in json.loads(raw):
            exports=locus.get('export_records', [])
            rows.append({'Endpoint':endpoint,'Protein':protein,'Requirement':requirement,
                         'Start':locus['start'],'End':locus['end'],'Peptide':locus['peptide'],
                         'State':locus['state'],
                         'Motif IDs':', '.join(sorted({r['motif_id'] for r in exports if r.get('motif_id')}))})
    return pd.DataFrame(rows)


def weighted_overlay(layers, concepts, routes, members, nodes, edges, *, include_isolates=False, route_styles=None):
    """Group existing candidate edges by displayed role while retaining their exact records."""
    aliases={role:key for key in concepts for role in ROLE_GROUPS.get(key,'').split()}
    endpoint_ids=set(edges[SOURCE])|set(edges[TARGET])
    shown=nodes if include_isolates else nodes[nodes.protein_id.isin(endpoint_ids)]
    layer_ids=dict(zip(LAYERS,layers))
    default_layer=layer_ids.get('Specialized downstream branches',next(iter(layers)))
    role_keys={}
    for role,group in shown.groupby('Network_role',sort=True):
        if role in aliases:continue
        key='role:'+role
        layer=group['Blueprint layer'].mode().iat[0]
        concepts[key]=(layer_ids.get(layer,default_layer),role_label(role,group))
        members[key]=group
        role_keys[role]=key
    mapping=nodes.Network_role.map({**aliases,**role_keys})
    keys=dict(zip(nodes.protein_id,mapping))
    projected=edges.assign(From=edges[SOURCE].map(keys),To=edges[TARGET].map(keys))
    evidence_by_pair={(a,b):group for (a,b),group in projected.groupby(['From','To'],sort=False)}
    existing={(route[0],route[1]):route for route in routes}
    existing.update({(end,start):(start,end,directed,relation) for start,end,directed,relation in routes if not directed})
    route_evidence={}
    for (a,b),group in evidence_by_pair.items():
        if a==b:continue  # Same-role candidate pairs remain available in the selected node's table.
        route=existing.get((a,b))
        if route is None:
            route=(a,b,False,'')
            routes.append(route)
            existing[a,b]=existing[b,a]=route
        route_evidence.setdefault(route,[]).append(group)
    summaries={}
    for route,groups in route_evidence.items():
        combined=pd.concat(groups,ignore_index=True)
        counts=combined['Evidence class'].value_counts()
        summaries[route]=(len(combined),', '.join(f'{grade}: {counts[grade]}' for grade in EVIDENCE_CLASSES if grade in counts))
        if route_styles is not None:
            grade=max(counts.index,key=lambda name:(counts[name],name))
            mean=combined[CURRENT_EDGE_SCORE].mean() if CURRENT_EDGE_SCORE in combined else None
            route_styles[route]=(grade,float(mean) if pd.notna(mean) else None)
    return summaries,projected


def role_inventory_panel(source_nodes,source_edges,nodes,links):
    with st.expander('Find library roles and check active filters'):
        st.caption('A role can be present in the library and hidden by the candidate classification or edge-class selection. '
                   'Use Classification in Filters and Edge evidence classes above to bring those records into view.')
        query=st.text_input('Find a weighted role, family or orthogroup',key='weighted_role_query').strip().casefold()
        roles=source_nodes.set_index('protein_id').Network_role
        in_scope=nodes.Network_role.value_counts()
        def by_role(edges):
            return pd.concat([edges[['Edge_ID',endpoint]].assign(Role=edges[endpoint].map(roles))[['Edge_ID','Role']]
                              for endpoint in (SOURCE,TARGET)]).drop_duplicates().Role.value_counts()
        library_edges,visible_edges=by_role(source_edges),by_role(links)
        rows=[]
        for role,group in source_nodes.groupby('Network_role',sort=True):
            label=role_label(role,group)
            families='; '.join(sorted(set(group.putative_audited_family.dropna())-{''}))
            ogs='; '.join(sorted(set(group.Orthogroup.dropna())-{''}))
            if query not in ' '.join((role,label,families,ogs)).casefold():continue
            tiers='; '.join(sorted(set(group.get('Classification confidence',pd.Series(dtype=str)).dropna())-{''}))
            rows.append({'Role':label,'Source role':role,'Family':families,'Orthogroup':ogs,'Catalogue confidence':tiers,
                         'Library nodes':len(group),'Nodes in scope':in_scope.get(role,0),
                         'Library interactions':library_edges.get(role,0),'Plotted interactions':visible_edges.get(role,0)})
        if rows:st.dataframe(pd.DataFrame(rows),hide_index=True,width='stretch',height=300)
        else:st.info('No weighted-library roles match this search and species selection.')


def compartment_inventory(nodes, edges):
    """Summarize current candidate labels without altering the scored records."""
    dimensions = {'Current_adhesome_tier':'Tier', 'Functional branch':'Branch',
                  'Network_role':'Role', 'putative_audited_family':'Family', 'Orthogroup':'Orthogroup'}
    headers = list(dimensions.values())
    candidates = nodes.loc[protein_mask(nodes)].reindex(
        columns=['protein_id', 'Species', *dimensions]).fillna('').rename(columns=dimensions)
    candidates['Connected'] = candidates.protein_id.isin(set(edges[SOURCE]) | set(edges[TARGET]))
    grouped = candidates.groupby(headers, sort=True)
    counts = grouped.agg(Candidates=('protein_id', 'size'), Connected=('Connected', 'sum'))
    counts['Isolated'] = counts.Candidates - counts.Connected
    species = grouped.Species.value_counts().unstack(fill_value=0)
    return counts.join(species).reset_index()


def blueprint_panel(source,nodes,app_url,links=None):
    try:
        layers,concepts,routes,anchors=parse_blueprint(source)
    except ValueError as error:
        st.info(f'The spatial blueprint could not be drawn. {error}')
        return
    prototype_routes=tuple(routes)
    roles={key:nodes[nodes.Network_role.isin(ROLE_GROUPS.get(key,'').split())] for key in concepts}
    if 'Functional branch' in nodes:
        roles.update({key:nodes[nodes['Functional branch'].eq(branch)&protein_mask(nodes)]
                      for key,branch in BRANCH_GROUPS.items() if key in concepts})
    summaries={}; projected=None; route_styles={}
    if links is not None and st.toggle('Show current weighted evidence',value=True,key='weighted_blueprint_overlay'):
        include_isolates=st.checkbox('Show roles without selected links',key='weighted_blueprint_isolates')
        summaries,projected=weighted_overlay(layers,concepts,routes,roles,nodes,links,include_isolates=include_isolates,route_styles=route_styles)
        st.caption('Patterned evidence links group weighted records under the active filters. '
                   'Outcome arrows follow the directional routes in the blueprint.')
    label=lambda key:concepts[key][1].replace('<br/>',' ')
    outputs=[node for node,(layer,_) in concepts.items() if layer==PHENOTYPE_LAYER]
    key='weighted_blueprint_focus'
    if st.session_state.get(key) not in {'',*concepts}:st.session_state[key]=''
    a,b=st.columns([2,1])
    focus=a.selectbox('Focus a cellular output, family, module or branch',
                      ['',*outputs,*(node for node in concepts if node not in outputs)],key=key,
                      format_func=lambda value:label(value) if value else 'All blueprint nodes')
    downstream=b.checkbox('Include downstream routes',value=True,key='weighted_blueprint_downstream',
                          disabled=focus in outputs)
    modes=[EDGE_CLASS_MODE,'Phenotype paths','Taxonomic restriction']
    if links is not None and CURRENT_EDGE_SCORE in links:modes.extend([EDGE_SCORE_COLOR,EDGE_SCORE_WIDTH])
    color_by=st.radio('Blueprint colors',modes,horizontal=True,key='weighted_blueprint_colors')
    if route_styles and color_by in (EDGE_CLASS_MODE,EDGE_SCORE_WIDTH):
        st.caption('Grouped links use the most frequent evidence class. Ties use the lower confidence class.')
    if route_styles and color_by in (EDGE_SCORE_COLOR,EDGE_SCORE_WIDTH):
        st.caption('Grouped links use mean endpoint support across scored records in the selected scope.')
    taxon_counts=None
    if color_by=='Taxonomic restriction':
        taxon_counts={}
        for role,frame in roles.items():
            if PROFILE_CLASS not in frame:continue
            classes=frame.drop_duplicates('protein_id')[PROFILE_CLASS].map(restriction_class).value_counts().to_dict()
            classes.pop(OTHER_TAXA,None)
            if classes:taxon_counts[role]=classes
        st.caption('Colored nodes contain restricted candidates in scope. Colored paths follow downstream blueprint routes from those nodes. Purple marks paths shared by both classes or nodes containing both.')
        if not taxon_counts:st.info('No restricted candidates map to blueprint nodes in the current selection.')
    if outputs:
        st.caption('Select a node to explore its evidence and routes, or select an outcome to trace the paths leading to it. '
                   'On narrow screens, scroll the figure horizontally to see the key.')
    counts={role:int(protein_mask(frame).sum()) for role,frame in roles.items()}
    entities={role:int((~protein_mask(frame)).sum()) for role,frame in roles.items()}
    def select_point():
        points=st.session_state.get('weighted_blueprint_plot',{}).get('selection',{}).get('points',[])
        selected=points[-1].get('customdata') if points else None
        if isinstance(selected,str) and selected in concepts:st.session_state[key]=selected
    with st.container(key='weighted_blueprint_frame'):
        plotly_chart(blueprint_figure(layers,concepts,routes,counts,focus,downstream,taxon_counts=taxon_counts,
                     weighted_routes=summaries,entity_counts=entities,hypothesis_routes=prototype_routes,
                     edge_mode=color_by,route_styles=route_styles),width='stretch',
                     filename='schisto_adhesome_spatial_blueprint',
                     key='weighted_blueprint_plot',on_select=select_point,selection_mode='points')
    with st.expander('Anchor submodules and candidate coverage'):
        for anchor,members in anchors.items():
            st.markdown(f'**{anchor.replace("<br/>"," · ")}** — '+', '.join(f'{label(node)} ({counts[node]})' for node in members))
    if focus and focus not in outputs:
        st.subheader(label(focus))
        candidates=roles[focus].copy()
        if candidates.empty:
            st.info('This blueprint node has no candidate mapped in the selected species.')
        else:
            candidates['Protein dossier']=candidates.protein_id.map(lambda pid:atlas_url(app_url,'Protein dossier',pid)).where(protein_mask(candidates))
            columns=['protein_id','protein_name','Node_type','Species','Orthogroup',PROFILE_CLASS,'Library_grade','Classification confidence',
                     'Functional branch','Functional module or role']
            columns.extend(field for field in (*CURRENT_NODE_FIELDS,*FRE_NODE_FIELDS,NODE_SCORE,NODE_COVERAGE,NODE_SUPPORT,OBSERVED_SCORE,NODE_FLOOR,'Sequence_motif_evidence_state') if field in candidates)
            columns.append('Protein dossier')
            st.dataframe(candidates.reindex(columns=columns),hide_index=True,width='stretch',
                         column_config={'Protein dossier':st.column_config.LinkColumn(display_text='Open dossier ↗')})
        if projected is not None:
            related=projected[projected.From.eq(focus)|projected.To.eq(focus)]
            if not related.empty:
                st.subheader('Weighted interaction records')
                fields=['Edge_ID',SOURCE,TARGET,'Species','Evidence class','Interaction_type','Mechanism',*CURRENT_EDGE_FIELDS,*FRE_EDGE_FIELDS,EDGE_SCORE,EDGE_COVERAGE]
                st.dataframe(related[[field for field in fields if field in related]],hide_index=True,width='stretch',height=310)


def weighted_panel(root,signature,candidates,motifs,app_url,*,visible_ids=None):
    st.subheader('Evidence-Weighted Schistosoma Adhesome Network')
    try:
        nodes,edges,evidence = cached_network(root,signature,candidates,motifs)
    except (OSError,ValueError,KeyError) as error:
        st.info(f'The weighted network needs readable source tables. {error}')
        return
    if nodes.attrs.get('stale_nodes'):
        st.caption(f'{nodes.attrs["stale_nodes"]:,} scored IDs are absent from the active workbook. The active view omits those nodes and {nodes.attrs["stale_edges"]:,} incident edge records.')
    family_scoring=FRE_NODE_SCORE in nodes and FRE_EDGE_SCORE in edges
    reconciled_scoring=CURRENT_NODE_SCORE in nodes and CURRENT_EDGE_SCORE in edges
    current_scoring=reconciled_scoring or family_scoring or (NODE_SCORE in nodes and EDGE_SCORE in edges)
    st.caption(f'Active weighted library: {int(protein_mask(nodes).sum()):,} candidate proteins, '
               f'{int((~protein_mask(nodes)).sum()):,} pathway entities and {len(edges):,} proposed interactions.')
    if reconciled_scoring:
        st.caption(f'Reconciled evidence: {nodes[CURRENT_NODE_SCORE].count():,} node scores, '
                   f'{edges[CURRENT_EDGE_SCORE].count():,} endpoint support scores and '
                   f'{edges[PAIR_SCORE].count():,} pair-specific support scores.')
        if 'Feature ledger comparison' in edges:
            revised=int(edges['Feature ledger comparison'].eq('Updated score differs from feature ledger').sum())
            if revised:st.caption(f'{revised:,} updated endpoint scores differ from the separate feature ledger. The weighted edge library supplies the graph scores; both values are available for comparison.')
    elif family_scoring:
        versions=', '.join(sorted(set(nodes.FRE_score_version)-{''}))
        st.caption(f'Family requirement evidence ({versions}): {nodes[FRE_NODE_SCORE].notna().sum():,} scored proteins '
                   f'and {edges[FRE_EDGE_SCORE].notna().sum():,} interactions with assessed endpoint support. '
                   'Endpoint support, assessment coverage and pair resolution are reported separately.')
    elif current_scoring:
        st.caption('Atlas scores summarize assessed evidence. Coverage and observed support are reported separately. '
                   'Blank scores indicate unassessed evidence. Historical scores and confidence classes remain in the evidence tables.')
    source_nodes,source_edges=nodes,edges
    nodes,edges=classification_scope(nodes,edges,visible_ids)
    evidence=evidence[evidence.sequence_id.isin(nodes.protein_id)]
    if nodes.empty:
        st.info('No weighted-library candidates match the current selection.')
        return
    class_counts = edges['Evidence class'].value_counts()
    breakdown = ' · '.join(f'{category} {class_counts.get(category,0):,}' for category in EVIDENCE_CLASSES)
    eligible = edges['Evidence class'].isin(NETWORK_CLASSES)&edges['Catalogue families match scored pair']
    graph_eligible = int(eligible.sum())
    scope='In the selected classifications across' if visible_ids is not None else 'Across all'
    st.caption(f'{scope} {nodes.Species.nunique()} species, {int(protein_mask(nodes).sum()):,} candidate proteins, '
               f'{int((~protein_mask(nodes)).sum()):,} pathway entities and '
               f'{len(edges):,} proposed interaction records ({breakdown}). '
               f'{graph_eligible:,} E1–E3 records qualify for the default graph. Select E4 to explore pathway and unresolved hypotheses.')
    reassigned = int((~nodes['Catalogue family matches scored family']).sum())
    if reassigned:
        st.caption(f'{reassigned:,} scored candidates have revised family assignments. '
                   'Their evidence records show both the scored family and the current catalogue assignment. '
                   'Spatial placement and candidate graph links use concordant assignments.')
    folder = Path(root)/WEIGHTED_LIBRARY
    blueprint = folder/'network_blueprint.txt'
    source = blueprint.read_text(encoding='utf-8-sig') if blueprint.is_file() else ''
    with st.expander('Blueprint and evidence scales'):
        if source:
            st.download_button('Download current Mermaid blueprint', source, blueprint.name, 'text/plain')
            st.caption('Use the download icon on the spatial plot for an image of the current blueprint.')
            st.code(source,language='mermaid')
        inventory = compartment_inventory(source_nodes, source_edges)
        st.download_button('Download current compartment family inventory',
                           inventory.to_csv(index=False), COMPARTMENT_INVENTORY, 'text/csv')
        if reconciled_scoring:
            st.write('Node evidence sums the reported architecture, domain and sequence component points on a 0–100 scale. '
                     'Endpoint support and pair-specific support are reported separately on a 0–100 scale. '
                     'The graph uses endpoint support for edge weights. Pair-specific scores and statuses are shown '
                     'in the evidence tables. Blank scores are unassessed and zero is a reported score.')
        elif family_scoring:
            st.write('Family-specific node scores summarize assessed architecture, functional domain and sequence requirements. '
                     'Edge support uses a 0–1 scale for assessed endpoint requirements. Pair-specific requirements have separate coverage and resolution. '
                     'Blank scores indicate unassessed evidence. Evidence classes retain their curated interpretation.')
        elif current_scoring:
            st.write('Node scores normalize observed architecture, domain and sequence support by assessed capacity. '
                     'Edge scores average assessed endpoint features. Unresolved pair requirements are reported separately. '
                     'Diamonds in the graph represent pathway entities such as lipids and complexes.')
        else:st.write('Legacy edge floors retain their reported 0–100 scale. Node floors combine architecture and domain support on a 0–75 scale.')
    left,right = st.columns(2)
    options = sorted(nodes.Species.unique())
    species = left.selectbox('Weighted network species', [*options,'All species'])
    classes = right.multiselect('Edge evidence classes', list(EVIDENCE_CLASSES), default=list(NETWORK_CLASSES),key='weighted_edge_classes')
    if species != 'All species':
        nodes = nodes[nodes.Species.eq(species)]
        edges = edges[edges.Species.eq(species)]
        source_nodes=source_nodes[source_nodes.Species.eq(species)]
        source_edges=source_edges[source_edges.Species.eq(species)]
    selected = edges[edges['Evidence class'].isin(classes)]
    qualifies=selected['Catalogue families match scored pair']
    if current_scoring:qualifies=qualifies&~selected.Edge_confidence.str.contains('not network-ready',case=False,regex=False)
    else:qualifies=qualifies&selected['Evidence class'].isin(NETWORK_CLASSES)
    links=selected[qualifies]
    role_inventory_panel(source_nodes,source_edges,nodes,links)
    motif_label = 'Candidates with specific rules'
    motif_count = int(nodes['Specific rule count'].gt(0).sum())
    contextual_matches = 'Canonical_sequence_rules_with_context_compatible_match'
    if 'context_supported_locus_count' in nodes:
        motif_label='Candidates with context-supported loci'
        motif_count=int(pd.to_numeric(nodes.context_supported_locus_count,errors='coerce').gt(0).sum())
    elif 'FRE_context_supported_locus_count' in nodes:
        motif_label='Candidates with context-supported loci'
        motif_count=int(pd.to_numeric(nodes.FRE_context_supported_locus_count,errors='coerce').gt(0).sum())
    elif current_scoring and 'Batch4_verified_motif_records' in nodes:
        motif_label='Candidates with verified motif records'
        motif_count=int(pd.to_numeric(nodes.Batch4_verified_motif_records,errors='coerce').gt(0).sum())
    elif contextual_matches in nodes:
        motif_label = 'Candidates with contextual sequence matches'
        motif_count = int(pd.to_numeric(nodes[contextual_matches],errors='coerce').gt(0).sum())
    for col,label,value in zip(st.columns(4),['Candidates','Network edges','Evidence records',motif_label],
                               [int(protein_mask(nodes).sum()),len(links),len(selected),motif_count]):
        col.metric(label,value)
    views=['Spatial hypothesis','Candidate-pair network','Node and edge evidence','Centrality and clustering']
    section = st.radio('Weighted network section',views,
                       horizontal=True,key='weighted_section')
    if section=='Spatial hypothesis':
        if source:blueprint_panel(source,nodes[nodes['Catalogue family matches scored family']],app_url,links)
        else:st.info('The Mermaid blueprint is unavailable in the current network library.')
        return
    taxonomic=False
    colors=EDGE_CLASS_MODE
    if section=='Candidate-pair network':
        modes=[EDGE_CLASS_MODE,'Taxonomic restriction']
        if CURRENT_EDGE_SCORE in links:modes.extend([EDGE_SCORE_COLOR,EDGE_SCORE_WIDTH])
        colors=st.radio('Candidate network colors',modes,horizontal=True,key='weighted_pair_colors')
        taxonomic=colors=='Taxonomic restriction'
        if taxonomic:
            st.caption('An edge uses the restricted class present at its endpoints. Purple connects candidates in different restricted classes.')
    if section!='Node and edge evidence':
        nodes = nodes[nodes['Catalogue family matches scored family']]
        isolate_key='weighted_hide_taxonomic_isolates' if taxonomic else 'weighted_hide_isolates'
        if st.checkbox('Hide unconnected candidates',value=not taxonomic,key=isolate_key):
            nodes = nodes[nodes.protein_id.isin(set(links[SOURCE]) | set(links[TARGET]))]
    if nodes.empty:
        st.info('No connected candidates match the selected species and evidence classes.')
        return
    names={role:role_label(role,group) for role,group in nodes.groupby('Network_role')}
    labels={row.protein_id:' · '.join(value for value in (row.protein_name,names[row.Network_role],row.Orthogroup,row.protein_id)
                                      if pd.notna(value) and value) for row in nodes.itertuples(index=False)}
    focus = st.selectbox('Inspect a candidate or pathway entity', ['']+list(labels),format_func=lambda pid:labels[pid] if pid else 'All visible nodes')
    if section=='Candidate-pair network':
        if colors in (EDGE_SCORE_COLOR,EDGE_SCORE_WIDTH):
            st.caption('Endpoint support uses a 0–100 scale. Dotted edges are unassessed. Arrows follow template endpoint order.')
        elif reconciled_scoring:
            st.caption('Focused edge widths use endpoint support. Arrows follow template endpoint order.')
        plotly_chart(network_plot(nodes,links,focus,taxonomic=taxonomic,edge_mode=colors),width='stretch')
    elif section=='Centrality and clustering':
        st.caption('Directed centrality follows template endpoint order and uses hop distances. Strength sums available edge weights on a 0–100 scale. '
                   'Communities use modularity on the undirected topology.')
        metrics = graph_metrics(nodes,links)
        st.dataframe(metrics,hide_index=True,width='stretch')
        st.download_button('Download weighted topology',metrics.to_csv(index=False),'weighted_topology.csv','text/csv')
    if focus:
        if focus in set(nodes.loc[protein_mask(nodes),'protein_id']):
            st.link_button('Open candidate dossier ↗',atlas_url(app_url,'Protein dossier',focus))
        selected = selected[selected[SOURCE].eq(focus)|selected[TARGET].eq(focus)]
    if section=='Node and edge evidence' or focus:
        node_evidence = nodes[nodes.protein_id.eq(focus)] if focus else nodes
        st.dataframe(project_evidence(ordered_evidence(node_evidence,
            ['protein_id','protein_name','Node_type','Species',PROFILE_CLASS,'Orthogroup','putative_audited_family','Scored family',
             'Catalogue family matches scored family','Network_role',*CURRENT_NODE_FIELDS,*FRE_NODE_FIELDS,NODE_SCORE,NODE_COVERAGE,NODE_SUPPORT,OBSERVED_SCORE,NODE_FLOOR,
             'Sequence_motif_points_25','Motif_scan_coverage_fraction','Sequence_motif_evidence_state',
             'Functional_interface_evidence_state']),compact=True),hide_index=True,width='stretch')
        if focus:
            st.dataframe(project_evidence(evidence[evidence.sequence_id.eq(focus)],compact=True),hide_index=True,width='stretch')
        st.dataframe(project_evidence(ordered_evidence(selected,
            ['Edge_ID','Species','Template_ID',SOURCE,'Source_taxonomic_class',TARGET,'Target_taxonomic_class','Edge_confidence','Original_edge_confidence',
             *CURRENT_EDGE_FIELDS,*FRE_EDGE_FIELDS,EDGE_SCORE,EDGE_COVERAGE,EDGE_SUPPORT,'Atlas_final_claim',WEIGHT,'Atlas_claim_status','Catalogue families match scored pair',
             'Pair_rule_coverage_fraction','Source_interface_rules_supported',
             'Target_interface_rules_supported','Motif_observation_summary']),compact=True),hide_index=True,width='stretch')
    if section=='Node and edge evidence' and not selected.empty:
        try:features=feature_evidence(root,signature)
        except (OSError,ValueError,KeyError) as error:st.info(f'Feature evidence needs review. {error}')
        else:
            if not features.empty:
                features=features[features.Edge_ID.isin(selected.Edge_ID)]
                if not features.empty:
                    st.subheader('Endpoint and pair requirements')
                    edge_id=st.selectbox('Inspect feature evidence for an edge',features.Edge_ID.unique())
                    fields=['Endpoint','protein_id','Requirement',*CURRENT_FEATURE_FIELDS,'FRE_assessment_state',FRE_FEATURE_SUPPORT,
                            'FRE_requirement_applicability','FRE_mapped_family_requirements','FRE_observation_sources',
                            'Atlas_feature_state','Atlas_feature_support_0_1',
                            'Batch4_motif_loci']
                    focused_features=features[features.Edge_ID.eq(edge_id)]
                    if reconciled_scoring:
                        inspect=[field for field in (*CURRENT_EDGE_FIELDS,'Feature ledger endpoint score',
                            'Feature ledger endpoint coverage','Feature ledger comparison') if field in selected]
                        st.dataframe(selected.loc[selected.Edge_ID.eq(edge_id),inspect],
                                     hide_index=True,width='stretch')
                        st.caption('A and B are the two template endpoints. PAIR rows record individual pair requirements. '
                                   'The pair score and status above summarize the interaction record.')
                    st.dataframe(project_evidence(ordered_evidence(focused_features,fields),compact=True),hide_index=True,width='stretch')
                    if 'motif_loci' in focused_features:
                        try:loci=feature_motif_loci(focused_features)
                        except (ValueError,TypeError,KeyError):st.info('Motif coordinates could not be expanded. See the original locus field in the evidence table.')
                        else:
                            if not loci.empty:
                                st.markdown('**Reconciled motif loci**')
                                st.dataframe(loci,hide_index=True,width='stretch')
                    st.download_button('Download scoped feature evidence',features.to_csv(index=False),FEATURE_FILE,'text/csv')
    c,d = st.columns(2)
    c.download_button('Download node evidence',nodes.to_csv(index=False),'weighted_nodes.csv','text/csv')
    d.download_button('Download edge evidence',selected.to_csv(index=False),'weighted_edges.csv','text/csv')
