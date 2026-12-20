"""Render the supplied comparative plots from the current Atlas selection."""
from dataclasses import dataclass
from base64 import b64encode
from io import BytesIO
from threading import RLock

import pandas as pd
import streamlit as st
from plot_family_groups import catalogue_family_names, common_family, plot_labels

OG = 'Orthology_Orthogroup'
FAM = 'putative_audited_family'
ARCH = 'Consolidated_architecture'
COLUMNS = ['Specie', 'protein_id', OG, FAM, ARCH, 'Adhesome_tier',
           'Orthology_reference_support', 'Orthology_HOG_status', 'missing_domain']

PLOT_OPTIONS = {
    'Core adhesion repertoire': 'core',
    'Orthogroup taxonomy and copy profiles': 'taxonomy',
    'Comparative domain architecture': 'architecture',
    'Kinase and Rho signalling': 'kinase',
    'Expanded adhesome architecture': 'expanded',
    'ECM and tetraspanin architecture': 'ecm',
}

DISPLAY_DPI = 300
DOWNLOAD_DPI = (220, 300, 600)
FIGURE_DIMENSIONS = {
    'core': (17.0, 8.3), 'taxonomy': (15.0, 10.0), 'architecture': (17.0, 12.0),
    'kinase': (19.0, 12.0), 'expanded': (21.0, 14.0), 'ecm': (22.0, 15.0),
}

@dataclass(frozen=True)
class Panel:
    engine: str
    stem: str
    title: str
    subtitle: str = ''


def workbook_fields(candidates, family_names=None):
    """Retain workbook evidence, using the Atlas's current identity fields."""
    frame = candidates.reindex(columns=COLUMNS).copy()
    for target, source in [('Specie', 'species'), ('protein_id', 'sequence_id'),
                           (OG, 'orthogroup'), (FAM, 'family')]:
        frame[target] = candidates[source]
    frame[OG] = frame[OG].fillna('').astype(str).str.strip()
    labels = frame[FAM].fillna('Unassigned')
    if family_names is None:
        family_names = catalogue_family_names(labels)
    frame['plot_family'] = labels.map(family_names).fillna(labels)
    return frame


def panels_for(engine, catalogue):
    """Construct the original comparison sets before applying user filters."""
    if engine == 'core':
        return [(Panel(engine, 'core_adhesome_repertoire', 'Core adhesion repertoire'), None)]
    if engine == 'taxonomy':
        return [(Panel(engine, 'adhesome_circos', 'Orthogroup taxonomy and copy profiles'), None)]
    if engine == 'architecture':
        import plot_adhesome_architecture_circos as architecture
        return [(Panel(engine, 'architecture_circos', 'Comparative domain architecture'), architecture.GROUPS)]
    if engine == 'kinase':
        import plot_kinase_rho_circos as kinase
        return [
            (Panel(engine, 'kinase_circos', 'Adhesion-associated kinase orthogroups',
                   'Selected kinase groups; ILK shown separately as a pseudokinase'), kinase.KINASES),
            (Panel(engine, 'rho_core_circos', 'Rho-family GTPases and kinase effectors',
                   'GTPases, ROCK, PAK and PKN are distinct molecular families'), kinase.RHO_CORE),
            (Panel(engine, 'rho_gef_circos', 'RhoGEF-associated orthogroups',
                   'Exchange-factor comparison'), kinase.regulator_groups(catalogue, 'GEF')),
            (Panel(engine, 'rho_gap_circos', 'RhoGAP-associated orthogroups',
                   'GTPase-activating protein comparison'), kinase.regulator_groups(catalogue, 'GAP')),
        ]
    if engine == 'expanded':
        import plot_expanded_architecture_circos as expanded
        old = {og for groups in (expanded.KINASES, expanded.RHO_CORE,
                                expanded.regulator_groups(catalogue, 'GEF'),
                                expanded.regulator_groups(catalogue, 'GAP'))
               for ids in groups.values() for og in ids}
        definitions = [
            ('structural_circos', 'Receptor and structural adhesion machinery',
             'Selected structural scaffolds', expanded.STRUCTURAL),
            ('actin_circos', 'Actin-regulatory compartment',
             'Actin assembly, turnover, organisation and contractile machinery', expanded.ACTIN),
            ('regulatory_circos', 'Regulatory and signalling adaptor machinery',
             'Selected PI3K, mTOR, phosphatase and adaptor groups', expanded.REGULATORY),
            ('trafficking_circos', 'Rab- and EHD-associated trafficking machinery',
             'Selected small GTPases, membrane remodellers and trafficking adaptors', expanded.TRAFFICKING),
        ]
        return [(Panel(engine, stem, title, subtitle),
                 {family: [og for og in ids if og not in old] for family, ids in groups.items()})
                for stem, title, subtitle, groups in definitions]
    import plot_ecm_tetraspanin_circos as ecm
    tetraspanins = catalogue.loc[catalogue[FAM].str.contains(r'\btetraspanin\b', case=False, na=False), OG]
    groups = {}
    for og, rows in catalogue[catalogue[OG].isin(tetraspanins) & catalogue[OG].ne('')].groupby(OG):
        classes = {ecm.tax_class(ref, status) for ref, status in
                   zip(rows.Orthology_reference_support, rows.Orthology_HOG_status)}
        label = classes.pop() if len(classes) == 1 else 'Unresolved references'
        groups.setdefault(label, []).append(og)
    order = ('Broad bilaterian', 'Narrower metazoan', 'Trematode references only',
             'Target-only HOG', 'Unresolved references')
    return [
        (Panel(engine, 'ecm_scaffolds_circos', 'ECM-associated scaffolds and ligands',
               'Matrix-associated families and extracellular ligand-like candidates'), ecm.SCAFFOLDS),
        (Panel(engine, 'ecm_remodelers_circos', 'Extracellular remodelers and interfaces',
               'Proteases, matrix remodellers and receptor-like candidates'), ecm.REMODELERS),
        (Panel(engine, 'tetraspanin_circos', 'Tetraspanin membrane-interface repertoire',
               'Family-associated profiles grouped by sampled reference breadth'),
         {label: groups[label] for label in order if label in groups}),
    ]


def panel_members(panel, groups, candidates, custom=False):
    """Intersect a comparison set with the active candidate selection."""
    if panel.engine == 'core':
        from plot_core_adhesome_repertoire import classify_rows
        records = candidates.astype(object).where(candidates.notna(), None).to_dict('records')
        membership = pd.DataFrame(classify_rows(records))
        eligible = membership.protein_id if not membership.empty else []
        members = candidates.loc[candidates.protein_id.isin(eligible)].copy()
        if not membership.empty:
            members['plot_family'] = members.protein_id.map(membership.set_index('protein_id').comparison_family)
        return members
    eligible = candidates[candidates[OG].ne('')].copy()
    if groups is None or custom:
        if custom:
            eligible['comparison_set'] = eligible['plot_family']
        return eligible
    mapping = {og: family for family, ids in groups.items() for og in ids}
    eligible = eligible[eligible[OG].isin(mapping)].copy()
    eligible['comparison_set'] = eligible[OG].map(mapping)
    if panel.engine == 'expanded':
        eligible = eligible[eligible.Adhesome_tier.ne('Adhesome-associated extracellular remodelers')]
    return eligible


def prepare_plot(panel, members, groups, topology=None, custom=False):
    """Apply the original aggregation algorithms to the visible members."""
    if panel.engine == 'core':
        from plot_core_adhesome_repertoire import classify_rows
        return pd.DataFrame(classify_rows(members.astype(object).where(members.notna(), None).to_dict('records')))
    if panel.engine == 'taxonomy':
        from plot_adhesome_circos import aggregate_frame
        return aggregate_frame(members)
    if panel.engine == 'architecture':
        import plot_adhesome_architecture_circos as engine
    elif panel.engine == 'kinase':
        import plot_kinase_rho_circos as engine
    elif panel.engine == 'expanded':
        import plot_expanded_architecture_circos as engine
    else:
        import plot_ecm_tetraspanin_circos as engine
    frame = members.copy()
    frame['profile'] = frame[ARCH].map(engine.signature)
    if panel.engine == 'ecm':
        frame['assigned'] = frame.Adhesome_tier.isin(engine.TIERS)
        frame = engine.attach_topology(frame, topology)
    else:
        frame['assigned'] = ~frame.Adhesome_tier.str.startswith('Unassigned', na=False)
    if panel.engine == 'architecture':
        order = sorted(frame.comparison_set.unique()) if custom else list(groups)
        result = engine.aggregate(frame, ['comparison_set', OG, 'profile'])
        result['order'] = result.comparison_set.map({family: i for i, family in enumerate(order)})
        result = result.sort_values(['order', OG, 'total', 'profile'],
                                    ascending=[True, True, False, True]).drop(columns='order').reset_index(drop=True)
        result.insert(0, 'profile_id', [f'P{i+1:02}' for i in range(len(result))])
    else:
        result = engine.aggregate(frame, groups)
    result['plot_label'] = result.comparison_set.map(plot_labels(result.comparison_set))
    return result


def domain_dictionary(data):
    domains = sorted({domain for profile in data.profile
                      for domain in profile.split(' → ') if domain != 'UNRESOLVED'})
    return pd.DataFrame({'domain_code': [f'D{i+1:02}' for i in range(len(domains))],
                         'annotation_label': domains})


def default_domain_order(definitions, catalogue, data, custom):
    if custom:
        return tuple(domain_dictionary(data).annotation_label)
    engine = definitions[0][0].engine
    if engine == 'architecture':
        from plot_adhesome_architecture_circos import signature
    elif engine == 'kinase':
        from plot_kinase_rho_circos import signature
    elif engine == 'expanded':
        from plot_expanded_architecture_circos import signature
    else:
        from plot_ecm_tetraspanin_circos import signature
    frames = [panel_members(panel, groups, catalogue) for panel, groups in definitions]
    profiles = pd.concat(frames)[ARCH].map(signature).drop_duplicates()
    return tuple(domain_dictionary(pd.DataFrame({'profile': profiles})).annotation_label)


# Matplotlib shares global rendering state across Streamlit sessions.
_RENDER_LOCK = RLock()


def figure_canvas(figure, dimensions, font_scale):
    """Keep the requested physical canvas and accommodate text outside its bounds."""
    from matplotlib.text import Text
    from matplotlib.transforms import Bbox

    if dimensions is not None:
        figure.set_size_inches(*dimensions, forward=False)
    if font_scale != 1:
        for text in figure.findobj(match=Text):
            text.set_fontsize(text.get_fontsize() * font_scale)

    # Measure the layout at the canvas DPI before allocating a high-resolution
    # raster. Preserve the chosen dimensions whenever the figure contents fit.
    figure.canvas.draw()
    bounds = figure.get_tightbbox(figure.canvas.get_renderer())
    width, height = figure.get_size_inches()

    def fitted_axis(start, end, length):
        if start >= 0 and end <= length:
            return 0, length
        start -= .08
        end += .08
        length = max(length, end - start)
        origin = max(end - length, min(0, start))
        return origin, length

    left, width = fitted_axis(bounds.x0, bounds.x1, width)
    bottom, height = fitted_axis(bounds.y0, bounds.y1, height)
    return Bbox.from_bounds(left, bottom, width, height)


@st.cache_data(show_spinner=False, max_entries=4)
def render_plot(panel, data, include_topology, image_format='png', dpi=DISPLAY_DPI,
                domain_order=None, dimensions=None, font_scale=1.0):
    """Return one figure as bytes without writing into the source library."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_hex

    with _RENDER_LOCK, matplotlib.rc_context({'svg.fonttype': 'none', 'font.family': 'DejaVu Sans'}):
        figure = None
        try:
            if panel.engine == 'core':
                from plot_core_adhesome_repertoire import plot
                figure = plot(data.to_dict('records'))
            elif panel.engine == 'taxonomy':
                from plot_adhesome_circos import plot
                figure = plot(data)
            elif panel.engine == 'architecture':
                from plot_adhesome_architecture_circos import plot
                figure = plot(data, domain_order=domain_order)
            else:
                if panel.engine == 'kinase':
                    from plot_kinase_rho_circos import plot
                elif panel.engine == 'expanded':
                    from plot_expanded_architecture_circos import plot
                else:
                    from plot_ecm_tetraspanin_circos import plot
                domains = domain_order if domain_order is not None else domain_dictionary(data).annotation_label.tolist()
                palette = [color for name in ('tab20', 'tab20b', 'tab20c') for color in plt.get_cmap(name).colors]
                colors = {domain: to_hex(palette[i % len(palette)]) for i, domain in enumerate(domains)}
                codes = {domain: f'D{i+1:02}' for i, domain in enumerate(domains)}
                args = (data, panel.stem, panel.title, panel.subtitle, None, colors, codes)
                figure = plot(*args, include_topology) if panel.engine == 'ecm' else plot(*args)
            canvas = figure_canvas(figure, dimensions, font_scale)
            output = BytesIO()
            figure.savefig(output, format=image_format, dpi=dpi, bbox_inches=canvas, facecolor='white')
            return output.getvalue()
        finally:
            if figure is not None:
                plt.close(figure)


def filter_values(label, values, key, **kwargs):
    options = sorted(set(values))
    st.session_state[key] = [value for value in st.session_state.get(key, []) if value in options]
    return st.multiselect(label, options, key=key, **kwargs)


def figure_controls(panel, key):
    width, height = FIGURE_DIMENSIONS[panel.engine]
    with st.expander('Figure size, fonts & export', expanded=True):
        a, b, c, d = st.columns(4)
        width = a.number_input('Width (in)', min_value=5.0, max_value=24.0, value=width,
                               step=.5, format='%.1f', key=key+'_width')
        height = b.number_input('Height (in)', min_value=4.0, max_value=18.0, value=height,
                                step=.5, format='%.1f', key=key+'_height')
        font_percent = c.slider('Font size (%)', min_value=50, max_value=200, value=100,
                                step=5, key=key+'_font_scale',
                                help='Scale titles, family labels, domain labels and legend text together.')
        dpi = d.selectbox('PNG export DPI', DOWNLOAD_DPI, index=1, key=key+'_export_dpi')
        st.caption('The preview is rendered at 300 DPI. The canvas expands if text extends beyond the selected dimensions.')
    return (width, height), font_percent / 100, dpi


def comparative_plots_panel(candidates, catalogue, topology):
    st.subheader('Comparative plots')
    st.caption('Choose a figure to generate its default comparison. The species, family, classification and search filters above also apply here.')
    plot_name = st.selectbox('Plot type', list(PLOT_OPTIONS), key='comparative_plot_type')
    engine = PLOT_OPTIONS[plot_name]
    try:
        all_rows = workbook_fields(catalogue)
        definitions = panels_for(engine, all_rows)
        if len(definitions) > 1:
            title = st.selectbox('Comparison panel', [panel.title for panel, _ in definitions],
                                 key=f'comparative_panel_{engine}')
            panel, groups = next(item for item in definitions if item[0].title == title)
        else:
            panel, groups = definitions[0]
        custom = False
        if engine == 'architecture':
            custom = st.radio('Comparison scope', ['Default comparison families', 'All selected families'],
                              horizontal=True, key='comparative_architecture_scope') == 'All selected families'
        family_names = all_rows.drop_duplicates(FAM).set_index(FAM).plot_family.to_dict()
        members = panel_members(panel, groups, workbook_fields(candidates, family_names), custom)
    except ImportError:
        st.error('The Matplotlib dependency is required to render comparative plots.')
        return
    except (ValueError, KeyError) as error:
        st.warning(f'The current candidate annotations cannot be plotted: {error}')
        return

    key = f'comparative_{panel.stem}_{int(custom)}'
    a, b = st.columns(2)
    with a:
        family_key = key+'_families'
        st.session_state[family_key] = list(dict.fromkeys(family_names.get(name, common_family(name))
                                                        for name in st.session_state.get(family_key, [])))
        families = filter_values('Plot protein families', members.plot_family, family_key,
                                 placeholder='All families in this comparison',
                                 help='Common family names include incomplete, extended and divergent architectural variants where the audited label identifies the family.')
    if families:
        members = members[members.plot_family.isin(families)]
    with b:
        groups_selected = filter_values('Plot orthogroups', members.loc[members[OG].ne(''), OG],
                                        key+'_groups', placeholder='All orthogroups in this comparison')
    if groups_selected:
        members = members[members[OG].isin(groups_selected)]
    labels = members.set_index('protein_id')[FAM].to_dict()
    proteins = filter_values('Candidate proteins (optional)', members.protein_id, key+'_proteins',
                             format_func=lambda pid: f'{pid} · {labels[pid]}',
                             placeholder='All candidates in this comparison')
    if proteins:
        members = members[members.protein_id.isin(proteins)]
    if members.empty:
        st.info('No candidates in this comparison match the current filters. Adjust your selection or choose another plot.')
        return
    if custom and len(members) == len(all_rows):
        st.info('Select protein families, orthogroups or individual candidates to compare their domain architectures.')
        return

    include_topology = engine == 'ecm' and st.checkbox('Include topology evidence track', value=True,
                                                       key=f'{key}_topology')
    topology_rows = (topology[topology.protein_id.isin(members.protein_id)] if include_topology else None)
    dimensions, font_scale, export_dpi = figure_controls(panel, key)
    st.caption(f'{members.protein_id.nunique():,} candidate proteins · {members.loc[members[OG].ne(""), OG].nunique():,} orthogroups. '
               'Counts and copy profiles reflect the active selection across the seven species tracks; zero can reflect filtering.')
    st.caption('Related architectural variants share a plot-family name. Figure labels use up to 15 characters; full family names, orthogroups and domain profiles remain in the plot data.')
    try:
        data = prepare_plot(panel, members, groups, topology_rows, custom)
        domain_order = (default_domain_order(definitions, all_rows, data, custom)
                        if engine not in ('core', 'taxonomy') else None)
        if engine == 'core':
            counts = data.status.value_counts()
            st.caption(f'{counts.get("primary", 0):,} primary candidates · '
                       f'{counts.get("alternative", 0):,} alternative candidates · '
                       f'{counts.get("excluded", 0):,} excluded by the repertoire rules.')
        with st.spinner('Rendering selected comparative plot…'):
            preview = render_plot(panel, data, include_topology, domain_order=domain_order,
                                  dimensions=dimensions, font_scale=font_scale)
    except (ValueError, KeyError, ImportError) as error:
        st.warning(f'The current candidate annotations cannot be plotted: {error}')
        return
    from PIL import Image
    with Image.open(BytesIO(preview)) as image:
        pixel_width, pixel_height = image.size
    # Passing the exact PNG as a data URL prevents Streamlit from resampling it
    # to its default content width. The browser scales it for responsive display.
    preview_url = 'data:image/png;base64,' + b64encode(preview).decode('ascii')
    st.image(preview_url, caption=panel.title, width='stretch')
    st.caption(f'Preview · {pixel_width:,} × {pixel_height:,} pixels · {DISPLAY_DPI} DPI')
    left, middle, right = st.columns(3)
    png_data = preview if export_dpi == DISPLAY_DPI else lambda: render_plot(
        panel, data, include_topology, 'png', export_dpi, domain_order, dimensions, font_scale)
    left.download_button(f'Download PNG ({export_dpi} DPI)', png_data,
                         f'{panel.stem}_{export_dpi}dpi.png', 'image/png', on_click='ignore', key=key+'_png')
    middle.download_button('Download vector SVG',
                           lambda: render_plot(panel, data, include_topology, 'svg', domain_order=domain_order,
                                               dimensions=dimensions, font_scale=font_scale),
                           f'{panel.stem}.svg', 'image/svg+xml', on_click='ignore', key=key+'_svg')
    right.download_button('Download plot data', data.to_csv(index=False),
                          f'{panel.stem}_data.csv', 'text/csv', on_click='ignore', key=key+'_csv')
    with st.expander('Plot data and candidate membership'):
        st.dataframe(data, hide_index=True, width='stretch')
        if engine not in ('core', 'taxonomy'):
            dictionary = pd.DataFrame({'domain_code': [f'D{i+1:02}' for i in range(len(domain_order))],
                                       'annotation_label': domain_order})
            st.download_button('Download domain annotation key', dictionary.to_csv(index=False),
                               f'{panel.stem}_domain_dictionary.csv', 'text/csv', on_click='ignore', key=key+'_domains')
        st.dataframe(members, hide_index=True, width='stretch')
        st.download_button('Download candidate membership', members.to_csv(index=False),
                           f'{panel.stem}_membership.csv', 'text/csv', on_click='ignore', key=key+'_members')
