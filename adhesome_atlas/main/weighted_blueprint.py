"""Spatial overview of the conceptual adhesome in network_blueprint.txt."""
from html import escape
from dataclasses import dataclass
from math import hypot
import re
from textwrap import wrap

import networkx as nx
import plotly.graph_objects as go
from plotly.colors import sample_colorscale
from orthogroup_profile import OTHER_TAXA, RESTRICTION_COLORS, combined_restriction


NODE = re.compile(r'^(\w+)\["([^"]+)"\]$')
LINK = re.compile(r'^(\w+)\s+(-->|---|-\.(.*?)\.->)\s+(\w+)$')
PALETTE = ['#946319','#1676a4','#68409a','#237752','#a44236','#a5326b','#345ea2','#485561']
PHENOTYPE_LAYER = 'L8'
PHENOTYPE_COLORS = {
    'MIG':'#0077a8', 'ANO':'#867400', 'FORCE':'#c55b0b',
    'ECMREM':'#167b55', 'REPRO':'#c32443', 'VES':'#743ba2',
}
NEUTRAL_ROUTE_COLOR = '#656d7a'
EDGE_COLORS = {'E1':'#14644c','E2':'#574696','E3':'#ab611e','E4':'#999ba4'}
EDGE_CLASS_MODE = 'Evidence class'
EDGE_SCORE_COLOR = 'Endpoint support · color'
EDGE_SCORE_WIDTH = 'Endpoint support · thickness'
EDGE_SCORE_SCALE = 'Viridis'
UNASSESSED_EDGE = '#a4aab5'
EVIDENCE_DASHES = {'E1':'dash', 'E2':'dashdot', 'E3':'dot', 'E4':'2px,5px'}
LAYER_CATEGORIES = (
    'Extracellular / ECM', 'Adhesion receptor', 'Core adhesome / scaffold',
    'Actin / cytoskeleton', 'Structural adhesome', 'Regulatory module',
    'Downstream effector', 'Cellular output',
)
DIAGRAM_WIDTH = 1120
LABEL_GUTTER = 164


def support_color(score):
    return UNASSESSED_EDGE if score is None else sample_colorscale(EDGE_SCORE_SCALE,[score/100])[0]


def add_support_colorbar(fig, *, placement=None):
    fig.add_trace(go.Scatter(x=[None,None],y=[None,None],mode='markers',showlegend=False,hoverinfo='skip',
                             marker={'color':[0,100],'colorscale':EDGE_SCORE_SCALE,'cmin':0,'cmax':100,
                                     'showscale':True,'colorbar':{'title':'Endpoint support','thickness':12,
                                                                 **(placement or {})}}))
    fig.add_trace(go.Scatter(x=[None],y=[None],mode='lines',name='Unassessed endpoint support',
                             line={'color':UNASSESSED_EDGE,'dash':'dot'},hoverinfo='skip'))


# Keep pathway neighbors in the same column when possible. New library roles
# fill the shortest column in their own layer and retain their source labels.
LAYER_COLUMNS = {
    'L1': ('ECM1 role:ADAMTS role:SPONDIN', 'ECM2', 'ECM3 role:MMP role:TOLLOID', 'ECM4 role:PERLECAN'),
    'L2': ('ITGA', 'ITGB', 'SYN', 'SURF'),
    'L3': ('TLN ILK FAK', 'KIND PINCH SRC SYK', 'VCL PARVIN PXN'),
    'L4': ('ACTN CFL MYO2 role:ARP2 role:F_ACTIN', 'FLN CORO MYOU role:ARP3 role:PLASTIN',
           'ZYX PROF role:ABI role:ARPC2', 'VASP ACT role:ACTOMYOSIN role:CORTACTIN role:WASP'),
    'L5': ('PLEC ZASP52', 'SUPV', 'IGMULTI role:NEURABIN', 'ECMREC'),
    'L6': ('DAB2IP PLCG GITPIX DLC GRB2 SHC', 'SRCIN1 PTEN DOCK P190 SOS',
           'PI3K PKA GEFH1 IQGAP RAS', 'PIP5K CRK LARG'),
    'L7': ('LIPID SURV', 'MECH ENDO', 'ACTBR IFA', 'MT'),
    'L8': tuple(PHENOTYPE_COLORS),
}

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


@dataclass(frozen=True)
class NodeBox:
    x: float
    y: float
    width: float
    height: float
    lines: tuple[str, ...]


def _blueprint_layout(layers, nodes):
    boxes, bands = {}, {}
    top = 0
    for layer in layers:
        members={identifier for identifier,(band,_) in nodes.items() if band==layer}
        columns=[[key for key in group.split() if key in members]
                 for group in LAYER_COLUMNS.get(layer, ('', '', '', ''))]
        placed={key for column in columns for key in column}
        span=(DIAGRAM_WIDTH-LABEL_GUTTER-16)/len(columns)
        max_chars=max(13,int((span-46)/7.8))
        labels={}
        for key in members:
            label=nodes[key][1].replace('<br/>',' ').replace('_',' ')
            lines=tuple(wrap(label,max_chars,break_long_words=False))
            labels[key]=(lines,10+16*len(lines))
        for key in sorted(members-placed,key=lambda key:nodes[key][1].casefold()):
            shortest=min(columns,key=lambda column:sum(labels[entry][1]+6 for entry in column))
            shortest.append(key)
        layer_height=max(64, max((sum(labels[key][1]+6 for key in column) for column in columns), default=0)+18)
        bands[layer]=(top,top-layer_height)
        for index,column in enumerate(columns):
            y=top-12
            for key in column:
                lines,height=labels[key]
                width=min(span-10,max(61,36+7.8*max(map(len,lines),default=0)))
                boxes[key]=NodeBox(LABEL_GUTTER+8+span*(index+.5),y-height/2,width,height,lines)
                y-=height+6
        top-=layer_height+8
    return boxes,bands


def blueprint_positions(layers, nodes):
    boxes,bands=_blueprint_layout(layers,nodes)
    return {key:(box.x,box.y) for key,box in boxes.items()},bands


def rounded_box(x0, x1, y0, y1, radius):
    return (f'M {x0+radius},{y0} L {x1-radius},{y0} Q {x1},{y0} {x1},{y0+radius} '
            f'L {x1},{y1-radius} Q {x1},{y1} {x1-radius},{y1} '
            f'L {x0+radius},{y1} Q {x0},{y1} {x0},{y1-radius} '
            f'L {x0},{y0+radius} Q {x0},{y0} {x0+radius},{y0} Z')


def connector_points(source, target, *, lane=0):
    """Anchor edges to pill borders and bow same-row routes away from labels."""
    dx,dy=target.x-source.x,target.y-source.y
    if abs(dy)<28:
        direction=1 if dx>0 else -1
        lift=direction*(max(source.height,target.height)/2+12+lane/2)
        return ([source.x,source.x+dx*.22,target.x-dx*.22,target.x],
                [source.y+direction*source.height/2,source.y+lift,target.y+lift,target.y+direction*target.height/2])
    direction=1 if dy>0 else -1
    start=source.y+direction*source.height/2
    end=target.y-direction*target.height/2
    delta=end-start
    return ([source.x,source.x+lane,target.x+lane,target.x],
            [start,start+delta*.28,end-delta*.28,end])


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


def add_blueprint_legend(fig, nodes, phenotype_colors, taxonomic, route_styles, edge_mode, entities):
    def swatch(group, label, **style):
        caption='<br>'.join(escape(line) for line in wrap(label,29,break_on_hyphens=False))
        fig.add_trace(go.Scatter(x=[None],y=[None],name=caption,legendgroup=group,
                                 legendgrouptitle_text=group,showlegend=True,hoverinfo='skip',**style))

    if taxonomic:
        for label,color in RESTRICTION_COLORS.items():
            swatch('Taxonomic restriction',label,mode='lines',line={'color':color,'width':3})
    else:
        for key,color in phenotype_colors.items():
            swatch('Biological outcome routes',nodes[key][1].replace('<br/>',' '),mode='lines',
                   line={'color':color,'width':3})
    for label,color in zip(LAYER_CATEGORIES,PALETTE):
        swatch('Layer and node category',label,mode='markers',marker={'color':color,'size':10})
    for label,dash in [('Annotated relationship','solid'),('Annotated context link','dash')]:
        swatch('Relationship and evidence',label,mode='lines',
               line={'color':NEUTRAL_ROUTE_COLOR,'width':2,'dash':dash})
    if route_styles:
        for grade,dash in EVIDENCE_DASHES.items():
            color=EDGE_COLORS[grade] if edge_mode in (EDGE_CLASS_MODE,EDGE_SCORE_WIDTH) else NEUTRAL_ROUTE_COLOR
            swatch('Relationship and evidence',f'{grade} weighted library link',mode='lines',
                   line={'color':color,'width':3,'dash':dash})
    swatch('Nodes in scope','Filled marker · candidates',mode='markers',marker={'color':NEUTRAL_ROUTE_COLOR,'size':9})
    swatch('Nodes in scope','Open marker · blueprint context',mode='markers',
           marker={'color':NEUTRAL_ROUTE_COLOR,'size':9,'symbol':'circle-open'})
    if entities:
        swatch('Nodes in scope','Diamond · pathway entity',mode='markers',
               marker={'color':NEUTRAL_ROUTE_COLOR,'size':9,'symbol':'diamond-open'})


def blueprint_figure(layers,nodes,routes,candidate_counts,focus='',downstream=False,*,taxon_counts=None,
                     weighted_routes=None,entity_counts=None,hypothesis_routes=None,
                     edge_mode=None,route_styles=None):
    weighted_routes=weighted_routes or {}
    route_styles=route_styles or {}
    entity_counts=entity_counts or {}
    boxes,bands=_blueprint_layout(layers,nodes)
    phenotypes=[key for key,(layer,_) in nodes.items() if layer==PHENOTYPE_LAYER]
    phenotype_colors={key:PHENOTYPE_COLORS.get(key,NEUTRAL_ROUTE_COLOR)
                      for key in dict.fromkeys((*PHENOTYPE_COLORS,*phenotypes)) if key in phenotypes}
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
        color=colors[layer]
        fig.add_shape(type='path',path=rounded_box(0,DIAGRAM_WIDTH,bottom,top,10),layer='below',
                      fillcolor='white',line={'width':1.2,'color':color})
        fig.add_shape(type='line',x0=LABEL_GUTTER-6,x1=LABEL_GUTTER-6,y0=bottom+10,y1=top-10,layer='below',
                      line={'width':1,'color':'#dbe1e6'})
        heading,separator,title=label.partition('. ')
        text='<br>'.join(escape(line) for line in wrap(title if separator else label,19))
        if separator:text=f'<b>{escape(heading)}<br>{text}</b>'
        fig.add_annotation(x=14,y=(top+bottom)/2,text=text,showarrow=False,align='left',
                           xanchor='left',font={'size':14,'color':'#000'})
    for index,route in sorted(enumerate(routes),key=lambda item:item[1] in active):
        start,end,directed,relation=route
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
        output_labels=', '.join(escape(nodes[key][1].replace('<br/>',' ')) for key in outputs)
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
        ends_in_output=end in phenotype_colors
        width=2.8 if selected else 2.4 if ends_in_output else 1.45 if exclusive or weighted else .9
        dash='dash' if relation else 'solid'
        if route in route_styles:
            grade,score=route_styles[route]
            dash=EVIDENCE_DASHES.get(grade,'dash')
            focused_phenotype=selected and focus in phenotype_colors and not taxonomic
            if edge_mode in (EDGE_CLASS_MODE,EDGE_SCORE_WIDTH) and not focused_phenotype:
                color=EDGE_COLORS.get(grade,NEUTRAL_ROUTE_COLOR)
            elif edge_mode==EDGE_SCORE_COLOR and not focused_phenotype:
                color=support_color(score)
            if edge_mode in (EDGE_SCORE_COLOR,EDGE_SCORE_WIDTH):
                route_hint+=f'<br>Mean endpoint support: {score:.2f}/100' if score is not None else '<br>Endpoint support unassessed'
            if edge_mode==EDGE_SCORE_WIDTH:
                width=(.8 if score is None else 1+3*score/100)+(1 if selected else 0)
        elif weighted:
            dash='dash'
        xs,ys=connector_points(boxes[start],boxes[end],lane=7*(index%5-2))
        fig.add_trace(go.Scatter(x=xs,y=ys,mode='lines',showlegend=False,
                      opacity=1 if selected or (ends_in_output and not focus) else .11 if focus
                              else .64 if weighted else .62 if exclusive else .38,
                      name=relation or ('Association' if directed else 'Undirected association'),
                      hovertemplate=(f'{escape(nodes[start][1].replace("<br/>"," "))} {"→" if directed else "—"} '
                                     f'{escape(nodes[end][1].replace("<br/>"," "))}{route_hint}<extra>%{{fullData.name}}</extra>'),
                      line={'color':color,'width':width,'dash':dash,'shape':'spline','smoothing':.7}))
        if directed and (selected or (not focus and ends_in_output)):
            vx,vy=xs[-2]-xs[-1],ys[-2]-ys[-1]
            head_length=min(1,14/max(hypot(vx,vy),1))
            fig.add_annotation(x=xs[-1],y=ys[-1],ax=xs[-1]+vx*head_length,ay=ys[-1]+vy*head_length,
                               xref='x',yref='y',axref='x',ayref='y',
                               text='',showarrow=True,arrowhead=2,arrowcolor=color,arrowwidth=1.5,standoff=2)
    for layer,color in colors.items():
        keys=[identifier for identifier,(band,_) in nodes.items() if band==layer]
        if not keys:continue
        tooltips=[]
        for key in keys:
            box=boxes[key]
            label='<br>'.join(map(escape,box.lines))
            count=candidate_counts.get(key,0); entities=entity_counts.get(key,0)
            summary=[f'{count} candidates in scope'] if count else []
            if entities:summary.append(f'{entities} pathway entities')
            tooltip=label+'<br>'+'<br>'.join(summary or ['Blueprint context'])
            marker_color=phenotype_colors.get(key,color)
            if taxonomic:
                tooltip+=''.join(f'<br>{escape(kind)}: {n}' for kind,n in taxon_counts.get(key,{}).items())
                marker_color=RESTRICTION_COLORS.get(node_classes.get(key),NEUTRAL_ROUTE_COLOR)
            tooltips.append(tooltip)
            left,right=box.x-box.width/2,box.x+box.width/2
            low,high=box.y-box.height/2,box.y+box.height/2
            outline=marker_color if not focus or key in highlighted else '#cbd1d8'
            if focus and key not in highlighted:marker_color='#aeb7c2'
            fig.add_shape(type='path',path=rounded_box(left,right,low,high,12),layer='above',
                          fillcolor='white',line={'color':outline,'width':2.5 if key==focus else 1})
            marker_x=left+13
            filled=bool(count) or key in phenotype_colors
            if entities and not filled:
                fig.add_shape(type='path',path=(f'M {marker_x-4},{box.y} L {marker_x},{box.y+4} '
                              f'L {marker_x+4},{box.y} L {marker_x},{box.y-4} Z'),
                              layer='above',fillcolor='white',line={'color':marker_color,'width':1.4})
            else:
                fig.add_shape(type='circle',x0=marker_x-4,x1=marker_x+4,y0=box.y-4,y1=box.y+4,
                              layer='above',fillcolor=marker_color if filled else 'white',
                              line={'color':marker_color,'width':1.3})
            fig.add_annotation(x=box.x+7,y=box.y,showarrow=False,captureevents=False,
                               text=f'<b>{label}</b>',align='center',font={'size':14,'color':'#000'})
        # Each invisible bar spans a full pill, so its label and marker are both clickable.
        fig.add_trace(go.Bar(x=[boxes[key].width for key in keys],y=[boxes[key].y for key in keys],
            base=[boxes[key].x-boxes[key].width/2 for key in keys],width=[boxes[key].height for key in keys],
            orientation='h',showlegend=False,customdata=keys,hovertext=tooltips,hovertemplate='%{hovertext}<extra></extra>',
            marker={'color':'rgba(7,23,36,0.01)','line':{'width':0}}))
    add_blueprint_legend(fig,nodes,phenotype_colors,taxonomic,route_styles,edge_mode,any(entity_counts.values()))
    score_color=bool(route_styles) and edge_mode==EDGE_SCORE_COLOR
    if score_color:
        add_support_colorbar(fig,placement={'orientation':'h','len':.45,'x':.55,'y':-.045,'yanchor':'top'})
    bottom=min(low for _,low in bands.values())
    fig.update_layout(title={'text':'<b>Scientific blueprint of the <i>Schistosoma</i> integrin adhesome</b>',
                             'xref':'paper','x':.5,'xanchor':'center'},
        height=max(820,int(-bottom)+104),clickmode='event+select',dragmode='pan',barmode='overlay',hovermode='closest',
        margin={'l':14,'r':246,'t':67,'b':95 if score_color else 15},paper_bgcolor='white',plot_bgcolor='white',
        font_color='#000',uirevision='|'.join(nodes),
        legend={'title':{'text':'<b>Blueprint key</b>'},'orientation':'v','x':1.015,'y':1,'yanchor':'top',
                'bgcolor':'white','bordercolor':'#c6cfd7','borderwidth':1,'tracegroupgap':10,
                'itemclick':False,'itemdoubleclick':False},
        xaxis={'visible':False,'range':[-5,DIAGRAM_WIDTH+5]},yaxis={'visible':False,'range':[bottom-5,5]})
    return fig
