"""Spatial overview of the conceptual adhesome in network_blueprint.txt."""
from html import escape
import re
from textwrap import wrap

import networkx as nx
import plotly.graph_objects as go
from plotly.colors import sample_colorscale
from orthogroup_profile import OTHER_TAXA, RESTRICTION_COLORS, combined_restriction


NODE = re.compile(r'^(\w+)\["([^"]+)"\]$')
LINK = re.compile(r'^(\w+)\s+(-->|---|-\.(.*?)\.->)\s+(\w+)$')
PALETTE = ['#94672b','#26779b','#6238a1','#20816b','#b85e48','#ad3879','#526ca0','#555e68']
PHENOTYPE_LAYER = 'L8'
PHENOTYPE_PALETTE = ['#1768ac','#bd541a','#007a5a','#7846a5','#856300','#ab356a']
NEUTRAL_ROUTE_COLOR = '#656d7a'
EDGE_COLORS = {'E1':'#14644c','E2':'#574696','E3':'#ab611e','E4':'#999ba4'}
EDGE_CLASS_MODE = 'Evidence class'
EDGE_SCORE_COLOR = 'Endpoint support · color'
EDGE_SCORE_WIDTH = 'Endpoint support · thickness'
EDGE_SCORE_SCALE = 'Viridis'
UNASSESSED_EDGE = '#a4aab5'


def support_color(score):
    return UNASSESSED_EDGE if score is None else sample_colorscale(EDGE_SCORE_SCALE,[score/100])[0]


def add_support_colorbar(fig):
    fig.add_trace(go.Scatter(x=[None,None],y=[None,None],mode='markers',showlegend=False,hoverinfo='skip',
                             marker={'color':[0,100],'colorscale':EDGE_SCORE_SCALE,'cmin':0,'cmax':100,
                                     'showscale':True,'colorbar':{'title':'Endpoint support','thickness':12}}))
    fig.add_trace(go.Scatter(x=[None],y=[None],mode='lines',name='Unassessed endpoint support',
                             line={'color':UNASSESSED_EDGE,'dash':'dot'},hoverinfo='skip'))


CORE_ORDER = ['TLN','KIND','VCL','ILK','PINCH','PARVIN','FAK','SRC','PXN']

# Match source roles to their explicitly named prototype nodes. The weighted
# overlay adds other source roles at their reported spatial layers.
ROLE_GROUPS = {
    'ECM2':'COLLAGEN_IV LAMININ_CHAIN LAMININ_ALPHA LAMININ_BETA',
    'ECM3':'ADAM','ITGA':'ITGA','ITGB':'ITGB','TLN':'TLN TLN_PARTIAL','KIND':'KINDLIN',
    'VCL':'VCL','PXN':'PAX_CAND PAXILLIN','FAK':'FAK','SRC':'SRC','SYK':'SYK','ILK':'ILK','PINCH':'PINCH',
    'PARVIN':'PARVIN','ACTN':'ACTN','FLN':'FILAMIN','VASP':'VASP','CFL':'COFILIN','PROF':'PROFILIN','ACT':'ACTIN',
    'MYO2':'MYOII','MYOU':'MYO_UNCONV','ZASP52':'ZASP_LIKE','SHC':'SHC','GRB2':'GRB2','SOS':'SOS','RAS':'RAS',
    'SRCIN1':'SRCIN1','PI3K':'PI3K','PIP5K':'PIPK','PTEN':'PTEN',
    'GITPIX':'GIT PIX_PARTIAL','DOCK':'DOCK',
}
BRANCH_GROUPS = {
    'LIPID':'Lipid-signaling branch',
    'MECH':'Mechanosensing and mechanotransduction branch',
    'ACTBR':'Actin cytoskeleton organization branch',
    'MT':'Microtubule organization and trafficking branch',
    'SURV':'Survival and proliferation branch',
    'ENDO':'Endocytic and recycling trafficking branch',
    'IFA':'Intermediate filament anchorage branch',
}


def parse_blueprint(source):
    layers, nodes, links, anchors = {}, {}, [], {}
    layer = ''
    for raw in source.splitlines():
        line = raw.strip()
        if not line or line.startswith(('%%','flowchart ')):
            continue
        if line.startswith('subgraph '):
            match = NODE.fullmatch(line.removeprefix('subgraph '))
            if match is None:
                raise ValueError(f'Unrecognized blueprint layer {line}')
            layer,label=match.groups()
            if layer!='Anchors':layers[layer]=label
        elif line=='end':
            layer=''
        elif match:=NODE.fullmatch(line):
            identifier,label=match.groups()
            if layer=='Anchors':anchors[identifier]=label
            elif layer in layers:nodes[identifier]=(layer,label)
            else:raise ValueError(f'Blueprint node {identifier} has no layer')
        elif match:=LINK.fullmatch(line):
            start,arrow,label,end=match.groups()
            if start!=end:links.append((start,end,arrow!='---',label or ''))
        else:
            raise ValueError(f'Unrecognized blueprint statement {line}')
    if not nodes or not layers:
        raise ValueError('The blueprint needs layers and nodes.')
    anchor_members={key:[] for key in anchors}
    routes=[]
    for start,end,directed,relation in dict.fromkeys(links):
        if start in nodes and end in anchors and relation=='defines':
            anchor_members[end].append(start)
        elif start in nodes and end in nodes:
            routes.append((start,end,directed,relation))
        else:
            raise ValueError(f'Blueprint link {start}–{end} has an unknown endpoint.')
    return layers,nodes,routes,{anchors[key]:members for key,members in anchor_members.items()}


def blueprint_positions(layers, nodes):
    positions, bands = {}, {}
    top = 0
    for layer in layers:
        members=[identifier for identifier,(band,_) in nodes.items() if band==layer]
        if layer=='L3':
            order={key:i for i,key in enumerate(CORE_ORDER)}
            members.sort(key=lambda key:order.get(key,len(order)))
        columns=3 if layer=='L3' else 4
        rows=[members[index:index+columns] for index in range(0,len(members),columns)]
        bottom=top-1.20-1.12*len(rows)
        bands[layer]=(top,bottom)
        for index,row in enumerate(rows):
            for column,identifier in enumerate(row):
                positions[identifier]=(100*(column+.5)/len(row),top-1.28-1.12*index)
        top=bottom-.20
    return positions,bands


def route_graph(routes):
    graph=nx.DiGraph()
    for start,end,directed,_ in routes:
        graph.add_edge(start,end)
        if not directed:graph.add_edge(end,start)
    return graph


def reachable_routes(graph, routes, focus, *, upstream=False):
    if focus not in graph:return set()
    walk=nx.ancestors if upstream else nx.descendants
    reachable=walk(graph,focus)|{focus}
    return {route for route in routes if set(route[:2])<=reachable}


def active_routes(routes, focus, downstream):
    result={route for route in routes if focus in route[:2]}
    if downstream:result.update(reachable_routes(route_graph(routes),routes,focus))
    return result


def add_blueprint_legend(fig, nodes, phenotype_colors, taxonomic, weighted=False, entities=False):
    def swatch(label, **style):
        fig.add_trace(go.Scatter(x=[None],y=[None],name=label,showlegend=True,hoverinfo='skip',**style))

    colors=RESTRICTION_COLORS if taxonomic else {nodes[key][1].replace('<br/>',' '):color for key,color in phenotype_colors.items()}
    for label,color in colors.items():
        swatch(label,mode='lines',line={'color':color,'width':3})
    swatch('Shared or other route',mode='lines',line={'color':NEUTRAL_ROUTE_COLOR,'width':2})
    swatch('Annotated relationship',mode='lines',line={'color':NEUTRAL_ROUTE_COLOR,'width':2,'dash':'dash'})
    if weighted:swatch('Weighted-library link',mode='lines',line={'color':NEUTRAL_ROUTE_COLOR,'width':2,'dash':'dot'})
    swatch('Candidates in scope',mode='markers',marker={'color':NEUTRAL_ROUTE_COLOR,'size':10})
    swatch('Blueprint context',mode='markers',marker={'color':NEUTRAL_ROUTE_COLOR,'size':10,'symbol':'circle-open'})
    if entities:swatch('Pathway entity',mode='markers',marker={'color':NEUTRAL_ROUTE_COLOR,'size':10,'symbol':'diamond-open'})


def blueprint_figure(layers,nodes,routes,candidate_counts,focus='',downstream=False,*,taxon_counts=None,
                     weighted_routes=None,entity_counts=None,hypothesis_routes=None,
                     edge_mode=None,route_styles=None):
    weighted_routes=weighted_routes or {}
    route_styles=route_styles or {}
    entity_counts=entity_counts or {}
    positions,bands=blueprint_positions(layers,nodes)
    phenotypes=[key for key,(layer,_) in nodes.items() if layer==PHENOTYPE_LAYER]
    phenotype_colors={key:PHENOTYPE_PALETTE[i%len(PHENOTYPE_PALETTE)] for i,key in enumerate(phenotypes)}
    paths=routes if hypothesis_routes is None else hypothesis_routes
    graph=route_graph(paths)
    upstream={key:reachable_routes(graph,paths,key,upstream=True) for key in phenotypes}
    route_outputs={route:[key for key in phenotypes if route in upstream[key]] for route in routes}
    downstream_edges=reachable_routes(graph,paths,focus) if downstream and focus not in upstream else set()
    active=upstream[focus] if focus in upstream else active_routes(routes,focus,False)|downstream_edges
    taxonomic=taxon_counts is not None
    node_classes={node:combined_restriction(counts) for node,counts in (taxon_counts or {}).items()}
    route_classes={route:set() for route in routes}
    for node,counts in (taxon_counts or {}).items():
        for route in reachable_routes(graph,paths,node):route_classes[route].update(counts)
    if taxonomic:
        for route in weighted_routes:
            for endpoint in route[:2]:route_classes[route].update(taxon_counts.get(endpoint,{}))
    highlighted={focus}|{node for route in active for node in route[:2]}
    fig=go.Figure()
    colors={layer:PALETTE[index%len(PALETTE)] for index,layer in enumerate(layers)}
    for layer,label in layers.items():
        top,bottom=bands[layer]
        fig.add_shape(type='rect',x0=0,x1=100,y0=bottom,y1=top,layer='below',
                      fillcolor='white',line={'width':1.5,'color':colors[layer]})
        fig.add_annotation(x=1,y=top-.37,text=f'<b>{escape(label)}</b>',showarrow=False,
                           xanchor='left',font={'size':14,'color':colors[layer]})
    for route in sorted(routes,key=lambda route:route in active):
        start,end,directed,relation=route
        x,y=positions[start];tx,ty=positions[end]
        selected=route in active
        outputs=route_outputs[route]
        exclusive=len(outputs)==1
        route_color=phenotype_colors[outputs[0]] if exclusive else NEUTRAL_ROUTE_COLOR
        if selected and focus in phenotype_colors:
            color=phenotype_colors[focus]
        elif selected and route not in downstream_edges:
            color=NEUTRAL_ROUTE_COLOR
        else:
            color=route_color
        output_labels=', '.join(escape(nodes[key][1]) for key in outputs)
        route_hint=f'<br>Leads to {output_labels}' if outputs else ''
        weighted=route in weighted_routes
        if weighted:
            number,classes=weighted_routes[route]
            route_hint+=f'<br>Weighted library: {number} interaction records<br>{escape(classes)}'
        if taxonomic:
            category=combined_restriction(route_classes[route])
            color=RESTRICTION_COLORS.get(category,NEUTRAL_ROUTE_COLOR)
            exclusive=category!=OTHER_TAXA
            if exclusive:route_hint+='<br>Downstream of '+', '.join(sorted(route_classes[route]))+' candidates'
        width=2.6 if selected else 1.8 if exclusive or weighted else 1
        if route in route_styles:
            grade,score=route_styles[route]
            if edge_mode in (EDGE_CLASS_MODE,EDGE_SCORE_WIDTH):
                color=EDGE_COLORS.get(grade,NEUTRAL_ROUTE_COLOR)
            elif edge_mode==EDGE_SCORE_COLOR:
                color=support_color(score)
            if edge_mode in (EDGE_SCORE_COLOR,EDGE_SCORE_WIDTH):
                route_hint+=f'<br>Mean endpoint support: {score:.2f}/100' if score is not None else '<br>Endpoint support unassessed'
            if edge_mode==EDGE_SCORE_WIDTH:
                width=(.8 if score is None else 1+3*score/100)+(1 if selected else 0)
        dx,dy=tx-x,ty-y
        if abs(dy)<.05:
            bow=.32 if dx>0 else -.26
            xs=[x,x+dx*.22,x+dx*.78,tx];ys=[y,y+bow,ty+bow,ty]
        else:
            xs=[x,x,tx,tx];ys=[y,y+dy*.23,y+dy*.77,ty]
        fig.add_trace(go.Scatter(x=xs,y=ys,mode='lines',showlegend=False,
                      opacity=1 if selected else .12 if focus else .85 if exclusive else .72 if weighted else .48,
                      name=relation or ('Association' if directed else 'Undirected association'),
                      hovertemplate=f'{escape(nodes[start][1])} {"→" if directed else "—"} {escape(nodes[end][1])}{route_hint}<extra>%{{fullData.name}}</extra>',
                      line={'color':color,'width':width,
                            'dash':'dot' if weighted else 'dash' if relation else 'solid','shape':'spline'}))
        if selected and directed:
            fig.add_annotation(x=tx,y=ty,ax=xs[2],ay=ys[2],xref='x',yref='y',axref='x',ayref='y',
                               text='',showarrow=True,arrowhead=2,arrowcolor=color,arrowwidth=1.55,standoff=8)
    for layer,color in colors.items():
        keys=[identifier for identifier,(band,_) in nodes.items() if band==layer]
        if not keys:continue
        labels=['<br>'.join(escape(line) for line in wrap(nodes[key][1].replace('<br/>',' '),26)) for key in keys]
        coords=[positions[key] for key in keys]
        marker_colors=[phenotype_colors.get(key,'#29175f' if key==focus else color) for key in keys]
        if taxonomic:marker_colors=[RESTRICTION_COLORS.get(node_classes.get(key),NEUTRAL_ROUTE_COLOR) for key in keys]
        tooltips=[]; symbols=[]
        for key,label in zip(keys,labels):
            count=candidate_counts.get(key,0); entities=entity_counts.get(key,0)
            summary=[f'{count} candidates in scope'] if count else []
            if entities:summary.append(f'{entities} pathway entities')
            tooltip=label+'<br>'+'<br>'.join(summary or ['Blueprint context'])
            if taxonomic:
                tooltip+=''.join(f'<br>{escape(kind)}: {n}' for kind,n in taxon_counts.get(key,{}).items())
            tooltips.append(tooltip)
            symbols.append('circle' if count else 'diamond-open' if entities else 'circle-open')
        fig.add_trace(go.Scatter(x=[p[0] for p in coords],y=[p[1] for p in coords],mode='markers+text',showlegend=False,
            text=labels,textposition='bottom center',textfont={'size':13,'color':'#000'},customdata=keys,
            hovertext=tooltips,hoverinfo='text',marker={'color':marker_colors,
              'symbol':symbols,
              'size':[19 if key==focus else 13 for key in keys],
              'opacity':[1 if not focus or key in highlighted else .26 for key in keys],
              'line':{'width':2}}))
    add_blueprint_legend(fig,nodes,phenotype_colors,taxonomic,bool(weighted_routes),any(entity_counts.values()))
    if route_styles and edge_mode in (EDGE_CLASS_MODE,EDGE_SCORE_WIDTH):
        for grade,color in EDGE_COLORS.items():
            fig.add_trace(go.Scatter(x=[None],y=[None],mode='lines',name=grade,
                                     line={'color':color,'width':3,'dash':'dot'},hoverinfo='skip'))
    if route_styles and edge_mode==EDGE_SCORE_COLOR:add_support_colorbar(fig)
    bottom=min(low for _,low in bands.values())
    fig.update_layout(height=int(62*-bottom)+145,clickmode='event+select',dragmode='pan',
        margin={'l':8,'r':8,'t':8,'b':10},paper_bgcolor='white',plot_bgcolor='white',font_color='#000',
        legend={'title':{'text':'Blueprint key'},'orientation':'h','x':0,'y':1.01,'yanchor':'bottom',
                'itemclick':False,'itemdoubleclick':False},
        xaxis={'visible':False,'range':[0,100]},yaxis={'visible':False,'range':[bottom-.05,.05]})
    return fig
