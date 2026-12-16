"""Navigation and read-only previews for the Atlas interface."""
from html import escape
from urllib.parse import urlencode, urlsplit, urlunsplit

import streamlit as st

from atlas_paths import WEIGHTED_LIBRARY, phylogeny_root
from navigation import HYPOTHESIS_PAGE, PAGES


PRIMARY_PAGES = (
    ('Introduction', 'Overview'),
    ('Orthology', 'Orthology'),
    ('Phylogeny', 'Phylogeny'),
    ('Interactions', 'Network workbench'),
    (HYPOTHESIS_PAGE, 'Hypothesis & simulator'),
)
NETWORK_NODES = {
    'ITGA': ('Integrin α', 91, 27),
    'ITGB': ('Integrin β', 309, 27),
    'TLN': ('Talin', 78, 99),
    'KIND': ('Kindlin', 286, 99),
    'ILK': ('ILK', 479, 99),
    'VCL': ('Vinculin', 78, 171),
    'ACT': ('Actin', 373, 171),
}
COPY_EXAMPLES = (
    ('Integrin α', 'Sman__Smp_126140'),
    ('Integrin β', 'Sman__Smp_089700'),
    ('ILK', 'Sman__Smp_079760'),
    ('Ena/VASP', 'Sman__Smp_039870'),
    ('Profilin', 'Sman__Smp_080920'),
)


def portal_url(base, page, **params):
    address = urlsplit(base or '')
    return urlunsplit((address.scheme, address.netloc, address.path,
                       urlencode(dict(view=page, **params)), ''))


def _open_page(page):
    st.session_state['atlas_page'] = page


def portal_navigation():
    active = st.session_state.get('atlas_page', 'Introduction')
    if active not in PAGES:
        active = 'Introduction'
    st.session_state['atlas_page'] = active
    primary = dict(PRIMARY_PAGES)
    with st.container(key='atlas_portal_navigation', horizontal=True, vertical_alignment='center', gap='small'):
        st.markdown('<div class="atlas-portal-brand"><span aria-hidden="true">αβ</span>'
                    '<strong>Schisto-Adhesome Atlas</strong></div>', unsafe_allow_html=True)
        for page, label in PRIMARY_PAGES:
            st.button(label, key='portal_nav_'+page, type='primary' if active==page else 'tertiary',
                      on_click=_open_page, args=(page,), help='Current workspace' if active==page else None)
        with st.popover(active if active not in primary else 'More workspaces', icon=':material/apps:'):
            for page in PAGES:
                if page not in primary:
                    st.button(page, key='portal_nav_'+page, type='primary' if active==page else 'tertiary',
                              on_click=_open_page, args=(page,), width='stretch')
    return active


def open_catalogue_search():
    """Use the existing annotation query on the catalogue entry point."""
    if st.session_state.get('catalogue_query', '').strip() and st.session_state['atlas_page'] not in (
        'Components', 'Motif explorer', 'Protein dossier',
    ):
        _open_page('Components')
        st.session_state['component_section'] = 'Candidate catalogue'


def _link(base, page, label, **params):
    url = escape(portal_url(base, page, **params), quote=True)
    return f'<a class="atlas-portal-link" href="{url}" target="_self">{escape(label)} <span aria-hidden="true">↗</span></a>'


def _network_preview(root):
    from weighted_blueprint import parse_blueprint

    try:
        source = (root/WEIGHTED_LIBRARY/'network_blueprint.txt').read_text(encoding='utf-8-sig')
        _, nodes, routes, _ = parse_blueprint(source)
    except (OSError, ValueError):
        return '<p class="atlas-portal-empty">Open the workbench to explore network evidence.</p>'
    positions = {key: value for key, value in NETWORK_NODES.items() if key in nodes}
    edges = []
    for source, target, directed, _ in routes:
        if source not in positions or target not in positions:
            continue
        _, x, y = positions[source]
        _, dest_x, dest_y = positions[target]
        if y == dest_y:
            direction = 1 if dest_x > x else -1
            start_x, end_x = x + direction*61, dest_x - direction*64
            path = f'M {start_x} {y} H {end_x}'
        else:
            direction = 1 if dest_y > y else -1
            start_y, end_y = y + direction*16, dest_y - direction*20
            mid_y = (start_y + end_y)/2
            path = f'M {x} {start_y} C {x} {mid_y} {dest_x} {mid_y} {dest_x} {end_y}'
        marker = ' marker-end="url(#atlas-preview-arrow)"' if directed else ''
        edges.append(f'<path d="{path}"{marker}/>')
    markers = [
        f'<g><rect x="{x-61}" y="{y-16}" width="122" height="32" rx="8" />'
        f'<text x="{x}" y="{y+5}">{escape(label)}</text></g>'
        for label, x, y in positions.values()
    ]
    return (
        '<svg class="atlas-network-preview" viewBox="0 0 560 194" role="img" '
        'aria-label="Blueprint excerpt showing integrin, adaptor and actin relationships">'
        '<defs><marker id="atlas-preview-arrow" orient="auto" markerWidth="6" markerHeight="6" refX="5" refY="3">'
        '<path d="M0 0 L6 3 L0 6Z" fill="#6d8da6"/></marker></defs>'
        '<g class="atlas-preview-edges">'+''.join(edges)+'</g>'
        '<g class="atlas-preview-nodes">'+''.join(markers)+'</g></svg>'
    )


def _tree_preview(root, app_url):
    from phylogeny_view import TREE, companion_path, layout, parse_newick

    group = 'OG0000422'
    try:
        folder = phylogeny_root(root)/'adhesome_candidates_list'/group
        tree = parse_newick(companion_path(folder, TREE).read_text(encoding='utf-8-sig'))
        positions, _, tips = layout(tree, cladogram=True)
    except (OSError, ValueError, IndexError):
        return ''
    if len(tips) < 2:
        return ''
    depth = max(x for x, _ in positions.values()) or 1
    branches = []
    for parent, (x, y) in positions.items():
        for child in parent.children:
            dest_x, dest_y = positions[child]
            branches.append(f'M {7+139*x/depth:.2f} {5+131*y/(len(tips)-1):.2f} '
                            f'V {5+131*dest_y/(len(tips)-1):.2f} H {7+139*dest_x/depth:.2f}')
    paths = ''.join(f'<path d="{path}"/>' for path in branches)
    return ('<div class="atlas-tree-mini"><svg viewBox="0 0 153 142" role="img" '
            f'aria-label="{group} cladogram preview">{paths}</svg>'
            f'{_link(app_url,"Phylogeny",group,orthogroup=group)}</div>')


def _copy_preview(candidates, app_url):
    species = sorted(candidates.species.unique())
    by_id = candidates.drop_duplicates('sequence_id').set_index('sequence_id').orthogroup
    examples = [(label, by_id.get(accession, '')) for label, accession in COPY_EXAMPLES]
    examples = [(label, group) for label, group in examples if group]
    counts = (candidates[candidates.orthogroup.isin([group for _, group in examples])]
              .groupby(['orthogroup','species']).sequence_id.nunique())
    headings = ''.join(f'<th scope="col" title="{escape(name)}">'
                       f'<i>{escape(name.split()[-1][:3])}.</i></th>' for name in species)
    shades = ['#f1f5f8','#e0ebf3','#bfd5e5','#9bbcd4','#719cbc']
    body = []
    for label, group in examples:
        cells = []
        for name in species:
            count = int(counts.get((group, name), 0))
            color = shades[min(count, len(shades)-1)]
            cells.append(f'<td style="background:{color}">{count}</td>')
        body.append(f'<tr><th scope="row">{_link(app_url,"Orthology",label,orthogroup=group)}</th>{"".join(cells)}</tr>')
    return ('<div class="atlas-copy-mini"><table aria-label="Candidate copies by species">'
            f'<thead><tr><th scope="col">Family</th>{headings}</tr></thead><tbody>{"".join(body)}</tbody>'
            '</table><p>Catalogue copies in selected orthogroups</p></div>')


def overview_dashboard(candidates, root, app_url):
    stats = (('Candidates', candidates.sequence_id.nunique()), ('Species', candidates.species.nunique()),
             ('Family labels', candidates.family.nunique()),
             ('Orthogroups', candidates.loc[candidates.orthogroup.ne(''),'orthogroup'].nunique()))
    totals = ''.join(f'<div><strong>{value:,}</strong><span>{label}</span></div>' for label, value in stats)
    st.markdown((
        '<section class="atlas-overview"><h1>Overview</h1>'
        '<p>Explore integrin adhesion across medically important <em>Schistosoma</em> species.</p>'
        f'<div class="atlas-overview-stats" aria-label="Catalogue summary">{totals}</div></section>'
        '<div class="atlas-overview-grid">'
        '<section class="atlas-workspace-card"><header><h2>Network workbench</h2>'
        f'{_link(app_url,"Interactions","Open network")}</header><div class="atlas-workspace-content">'
        f'{_network_preview(root)}<p>Excerpt from the spatial adhesion blueprint</p></div></section>'
        '<section class="atlas-workspace-card"><header><h2>Orthology &amp; phylogeny</h2>'
        f'{_link(app_url,"Orthology","Open orthology")}</header><div class="atlas-workspace-content atlas-comparison">'
        f'{_tree_preview(root,app_url)}{_copy_preview(candidates,app_url)}</div></section>'
        '<section class="atlas-workspace-card atlas-simulation-card"><header><h2>Simulation engine</h2>'
        f'{_link(app_url,HYPOTHESIS_PAGE,"Open linked workspace")}</header>'
        '<div class="atlas-workspace-content"><div class="atlas-clutch" aria-label="Integrin to talin to vinculin">'
        '<strong>Integrin</strong><span aria-hidden="true">→</span><strong>Talin</strong>'
        '<span aria-hidden="true">→</span><strong>Vinculin</strong></div>'
        '<p>Compare <em>Schistosoma</em> and reference adhesion scenarios in the linked workspace.</p>'
        '</div></section></div>'
    ), unsafe_allow_html=True)
