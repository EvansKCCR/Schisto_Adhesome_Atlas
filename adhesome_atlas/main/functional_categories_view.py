"""Supported functional repertoire and independent localization evidence."""
import pandas as pd
import plotly.express as px
import streamlit as st

from figure_exports import plotly_chart
from functional_categories import CATEGORIES,COLORS,assigned_context,summary_tables,support_state


def component_summary_panel(candidates, view):
    frame=candidates.drop_duplicates('sequence_id').copy()
    frame['Family support']=support_state(frame)
    supported=frame['Family support'].isin(['specific supported','broad supported'])
    unresolved=frame['Family support'].eq('unresolved')
    for box,label,value in zip(st.columns(3),['Catalogue proteins','Supported family identity','Unresolved family identity'],
                               [len(frame),supported.sum(),unresolved.sum()]):
        box.metric(label,f'{value:,}')
    fields={'Protein name':'candidate_annotation','Functional module or role':'Specific_module_or_role',
            'Functional branch':'Primary_functional_branch','Adhesome tier':'Adhesome_tier',
            'Functional category':'module','Protein family':'family'}
    fields={label:field for label,field in fields.items() if field in frame}
    scopes={'Supported family identities':supported,'Unresolved family identities':unresolved,
            'All catalogue proteins':pd.Series(True,index=frame.index)}
    a,b=st.columns(2)
    basis=a.selectbox('Summarize by',list(fields),index=int(view=='Summary graphs' and 'Specific_module_or_role' in frame),key='component_grouping')
    scope=b.selectbox('Candidate scope',list(scopes),key='component_summary_scope')
    subset=frame.loc[scopes[scope]].copy()
    grouping=subset[fields[basis]].fillna('').astype(str).str.strip()
    if basis in ['Functional module or role','Functional branch','Adhesome tier','Functional category']:
        grouping=assigned_context(grouping)
    missing=int(grouping.eq('').sum())
    if missing:
        include=st.checkbox('Include records with no '+basis.lower()+' assignment',value=False,key='component_include_unassigned')
        st.caption(f'{missing:,} proteins in this scope have no {basis.lower()} assignment.')
        if not include:subset=subset.loc[grouping.ne('')].copy()
    subset[basis]=grouping.reindex(subset.index).replace('','Not assigned')
    if subset.empty:
        st.info('No proteins with this classification match the selected scope.')
        return
    counts=subset.groupby([basis,'species'],as_index=False).sequence_id.nunique().rename(columns={'sequence_id':'Proteins','species':'Species'})
    summary=(subset.groupby(basis,as_index=False).agg(Proteins=('sequence_id','nunique'),
             Species=('species','nunique'),Orthogroups=('orthogroup',lambda ids:ids[ids.ne('')].nunique()))
             .sort_values(['Proteins',basis],ascending=[False,True]))
    if view!='Summary statistics':
        length=st.select_slider('Maximum groups in figure',options=[10,20,30,50],value=20,key='component_graph_limit')
        labels=summary[basis].head(length).tolist()
        visible=counts[counts[basis].isin(labels)]
        if view=='Comparative lab':
            matrix=visible.pivot(index=basis,columns='Species',values='Proteins').reindex(labels).fillna(0).astype(int)
            figure=px.imshow(matrix,aspect='auto',text_auto=True,color_continuous_scale='Greens',
                             labels={'color':'Proteins'},title=f'{basis} across species',height=max(410,30*len(labels)+130))
        else:
            figure=px.bar(visible,x='Proteins',y=basis,color='Species',orientation='h',
                          category_orders={basis:labels[::-1]},title=f'Candidate counts by {basis.lower()}',
                          height=max(410,31*len(labels)+130))
        plotly_chart(figure,width='stretch')
        st.caption(f'Figure shows {len(labels):,} of {len(summary):,} groups. The table includes the full selection.')
    st.dataframe(summary,hide_index=True,width='stretch',height=410)
    a,b=st.columns(2)
    a.download_button('Download group summary',summary.to_csv(index=False),'component_group_summary.csv','text/csv')
    b.download_button('Download species-level counts',counts.to_csv(index=False),'component_species_counts.csv','text/csv')
    if view=='Summary statistics':
        with st.expander('Species, family support and grades'):
            fields=['species','Family support','grade','assignment_confidence']
            if 'Classification_confidence' in subset:fields.append('Classification_confidence')
            st.dataframe(subset.groupby(fields,dropna=False).sequence_id.nunique().reset_index(name='Proteins'),
                         hide_index=True,width='stretch')


def functional_category_panel(candidates):
    st.subheader('Supported families by functional category')
    st.write('Functional categories follow supported family identities. Localization and membrane-topology predictions are evaluated separately. Counts use unique protein identifiers within the active sidebar filters.')
    modules,total,families,species=summary_tables(candidates)
    counts=total.iloc[0]
    boxes=st.columns(4)
    for box,label,value in zip(boxes,['Unique proteins','Supported proteins','Supported family labels','Unassigned / unresolved'],
        [counts['Unique proteins'],counts['Specific supported']+counts['Broad supported'],counts['Supported family labels'],
         modules.loc[modules.Category.eq(CATEGORIES[-1]),'Unique proteins'].sum()]):
        box.metric(label,f'{int(value):,}')
    st.caption('Supported = specific supported + broad supported in family_support_level. A/B grades are retained independently. Provisional, ambiguous and unresolved family identities stay in the unassigned category. Orthogroup counts can overlap categories and must not be summed.')
    labels=['Specific supported','Broad supported','Provisional','Ambiguous','Unresolved']
    display=['Category','Unique proteins']+labels+['Supported family labels','Unique orthogroups']
    curated={'Adhesome_tier','Primary_functional_branch'}<=set(candidates)
    tabs=st.tabs(['Functional repertoire','Family breakdown','Localization evidence']+
                 (['Curated tiers and branches'] if curated else []),key='functional_explorers')
    with tabs[0]:
        include=st.checkbox('Include the unassigned category in figures',key='functional_include_unassigned')
        chart_categories=CATEGORIES if include else CATEGORIES[:-1]
        data=modules.loc[modules.Category.isin(chart_categories),['Category']+labels].melt(id_vars='Category',value_vars=labels,var_name='Family support',value_name='Unique proteins')
        plotly_chart(px.bar(data,y='Category',x='Unique proteins',color='Family support',orientation='h',
            category_orders={'Category':chart_categories,'Family support':labels},
            color_discrete_map=dict(zip(labels,['#24734c','#73b69a','#d8b04c','#c47562','#cbd3d0'])),
            height=440,hover_data={'Unique proteins':':,'},title='Family identity support by functional category'),width='stretch')
        st.dataframe(pd.concat([modules,total],ignore_index=True)[display],hide_index=True,width='stretch')
        if len(species):
            matrix=species.pivot(index='module',columns='species',values='Unique proteins').reindex(chart_categories).fillna(0).astype(int)
            plotly_chart(px.imshow(matrix,aspect='auto',color_continuous_scale='Greens',text_auto=True,
                height=430,labels={'x':'Species','y':'Functional category','color':'Proteins'},
                title='Functional repertoire across species'),width='stretch')
    with tabs[1]:
        selected=st.multiselect('Functional categories',CATEGORIES,default=CATEGORIES[:-1],key='functional_category_filter')
        subset=families[families.Category.isin(selected)] if len(families) else families
        st.dataframe(subset[[c for c in ['Category','Family']+display[1:] if c in subset]],hide_index=True,width='stretch')
        if len(subset):
            counts=subset.assign(Supported=subset['Specific supported']+subset['Broad supported'])
            counts=counts[counts.Supported.gt(0)]
            if len(counts):plotly_chart(px.bar(counts,y='Family',x='Supported',color='Category',orientation='h',
                color_discrete_map=COLORS,height=max(420,len(counts)*23),hover_data=['Specific supported','Broad supported'],
                title='Supported protein families'),width='stretch')
    with tabs[2]:
        st.write('Single-location DeepLoc means one recorded location label; it does not express a numerical confidence probability. Membrane+TM requires a Cell membrane label and a predicted TM segment. Strict membrane+TM requires that sole location. Strict extracellular+SP requires the sole Extracellular label, both SignalP and DeepTMHMM signal peptides, and no TM segment.')
        st.dataframe(pd.concat([modules,total],ignore_index=True)[['Category','Unique proteins']+list(modules.columns[9:])],hide_index=True,width='stretch')
        st.caption('Membrane-actin clutch is a functional position: peripheral membrane adaptors can participate without a TM segment. Functional placement preserves every original localization prediction in candidate profiles.')
    if curated:
        with tabs[3]:
            dimensions=['Adhesome_tier','Primary_functional_branch']
            if 'Specific_module_or_role' in candidates:dimensions.append('Specific_module_or_role')
            breakdown=(candidates.groupby(dimensions+['candidate_annotation','family'],dropna=False)
                       .sequence_id.nunique().reset_index(name='Candidates'))
            choices=sorted(breakdown.Adhesome_tier.dropna().unique())
            tiers=st.multiselect('Curated adhesome tiers',choices,default=assigned_context(pd.Series(choices)).replace('',None).dropna().tolist())
            breakdown=breakdown[breakdown.Adhesome_tier.isin(tiers)].sort_values('Candidates',ascending=False)
            st.dataframe(breakdown,hide_index=True,width='stretch')
            st.download_button('Download curated functional classifications',breakdown.to_csv(index=False),
                               'curated_functional_classifications.csv','text/csv')
    for label,frame,filename in [('Download category summary',pd.concat([modules,total],ignore_index=True),'functional_category_summary.csv'),
        ('Download family breakdown',families,'functional_family_breakdown.csv'),('Download species summary',species,'functional_species_summary.csv')]:
        st.download_button(label,frame.to_csv(index=False).encode('utf-8'),filename,'text/csv',key=filename)
