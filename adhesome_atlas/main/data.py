"""Read primary annotations and refresh derived multi-species Atlas inventories."""
from pathlib import Path
import hashlib
import re
from zipfile import ZipFile
import pandas as pd
from library_refresh import CONSENSUS_EXPORTS, DERIVED_FILES, ORTHOGROUP_EXPORT, _write_changed, module_annotations,refresh_derived
from atlas_paths import CANDIDATE_WORKBOOK, MAIN_LIBRARY, candidate_workbook, consensus_root
from motif_library import load_specific, motif_rows
ROOT=Path(__file__).resolve().parents[1]
SCHEMA_VERSION='atlas-data-9'
CANDIDATE_FILE=CANDIDATE_WORKBOOK
CANDIDATE_SHEET='Audited_family_assignment'
CDD_FILE=f'{MAIN_LIBRARY}/NCBI_CDD.xlsx'
CDD_SHEET='NCBI_CDD_selected_hits'
DIRECT_FILE=f'{MAIN_LIBRARY}/Direct_orthologues.xlsx'
TOPOLOGY_FILE=f'{MAIN_LIBRARY}/Topology_predictions.xlsx'
SPECIES={'Sbovis':'Schistosoma bovis','Scura':'Schistosoma curassoni','Shae':'Schistosoma haematobium','Sinter':'Schistosoma intercalatum','Sjap':'Schistosoma japonicum','Sman':'Schistosoma mansoni','Srhoda':'Schistosoma rodhaini'}

AUDIT_COLUMNS=['sequence_id','species','family','protein_name','grade','assignment_confidence',
    'family_support_level','annotation_resolution','family_decision','identity_rule',
    'identity_competitors','alternative_family_hypotheses','equally_ranked_hypotheses',
    'stage1_family_hypothesis','annotation_notes']


def normalize_audit_columns(frame):
    """Expose canonical audit headers while retaining original columns and values."""
    result=frame.copy()
    for canonical in AUDIT_COLUMNS:
        aliases=[column for column in frame.columns if column!=canonical and
            re.sub(r'[\s_]+','_',str(column).strip()).casefold()==canonical.casefold()]
        for alias in aliases:
            if canonical not in result:result[canonical]=frame[alias]
            else:
                missing=result[canonical].isna() | result[canonical].astype(str).str.strip().eq('')
                result[canonical]=result[canonical].where(~missing,frame[alias])
    return result


def family_audit_table(frame):
    normalized=normalize_audit_columns(frame)
    available=[column for column in AUDIT_COLUMNS if column in normalized]
    missing=[column for column in AUDIT_COLUMNS if column not in normalized]
    return normalized.loc[:,available].copy(),missing

def annotate_motif_sites(sites,candidates):
    """Attach every distinct label per protein without expanding or dropping motif rows."""
    fields=['family','species','candidate_annotation']
    def labels(values):
        return ' | '.join(dict.fromkeys(str(value) for value in values
            if pd.notna(value) and str(value).strip()))
    grouped=candidates.groupby('sequence_id',sort=False)
    annotation=grouped[fields].agg(labels).reset_index()
    # Retain original motif columns if a future motif library has its own annotations.
    used=set(sites.columns);renames={}
    for field in fields:
        target=field
        while target in used:target='catalogue_'+target
        renames[field]=target;used.add(target)
    annotation=annotation.rename(columns=renames)
    result=sites.merge(annotation,on='sequence_id',how='left',validate='many_to_one',sort=False)
    counts=grouped.size()
    repeated=counts[(counts>1)&counts.index.isin(sites.sequence_id)]
    result.attrs['motif_annotation_summary']={
        'repeated_protein_ids':repeated.index.tolist(),
        'catalogue_records_for_repeated_ids':int(repeated.sum())}
    return result


def source_files():
    folders=['files','family_specific_candidate_fasta','resource_library','adhesome_network','orthology','Phylogeny','family_phylogeny']
    library=[p for folder in folders for p in (ROOT/folder).rglob('*') if p.is_file() and not p.name.startswith('~$') and p.suffix.lower() not in {'.pyc','.tmp'}]
    documents=[p for p in ROOT.iterdir() if p.is_file() and p.suffix.lower() in {'.md','.jpeg','.png','.pptx','.html'}]
    documents.extend(p for folder in (ROOT/'notes',ROOT/'branding') if folder.exists()
                     for p in folder.iterdir() if p.is_file() and p.suffix.lower() in {'.md','.txt','.jpeg','.png','.pptx','.html'})
    documents.extend(p for p in (ROOT/'data/literature').glob('*.json')
                     if p.name in {'reference_sources.json','simulator_mechanisms.json'})
    return sorted(library+documents)

def fingerprint(root=None):
    base=Path(root) if root is not None else ROOT
    files=source_files() if base==ROOT else [p for folder in ['files','family_specific_candidate_fasta','resource_library','adhesome_network','orthology','Phylogeny','family_phylogeny'] for p in (base/folder).rglob('*') if p.is_file()]+[p for p in base.glob('*.md')]+[p for p in (base/'notes').glob('*.md')]
    # Generated mirrors cannot trigger a self-refresh cycle; primary inputs still do.
    signature=[]
    content_sensitive={candidate_workbook(base).relative_to(base).as_posix(),
                       'files/Schisto_adhesome_focused_literature_crosswalk.xlsx','notes/Target_prioritization.md'}
    for path in sorted(files):
        if path.name in DERIVED_FILES or path.name.startswith('~$') or path.suffix.lower() in {'.tmp','.pyc'}:continue
        try:stat=path.stat()
        except FileNotFoundError:continue  # An atomic save may temporarily replace a file.
        name=path.relative_to(base).as_posix();digest=''
        if name in content_sensitive:
            try:digest=hashlib.sha256(path.read_bytes()).hexdigest()
            except OSError:digest='pending-save'  # The loader's retry state handles locked files.
        signature.append((name,stat.st_mtime_ns,stat.st_size,digest))
    return tuple(signature)

def fasta(path):
    return fasta_records(path.read_text(encoding='utf-8-sig'))


def fasta_records(text):
    records={};key=None
    for line in text.splitlines():
        if line.startswith('>'): key=line[1:].split()[0];records[key]=''
        elif key: records[key]+=line.strip()
    return records

def remove_absence_flags(frame):
    """Remove negative experiment labels while retaining positive evidence and prose."""
    pattern = r'(?i)^\s*(?:no[ _-]+experiment(?:al[ _-]+evidence)?(?:[ _-]+available)?[.!]?|no Schistosoma-specific (?:evidence|publication match) assigned(?: from this curated search)?[.!]?)\s*$'
    return frame.replace(to_replace=pattern, value=None, regex=True)


def adapt_candidate_library(frame, root=ROOT):
    """Adapt the audited workbook to existing Atlas field names."""
    from functional_categories import UNASSIGNED,assign_modules,support_state,workbook_categories

    df=normalize_audit_columns(remove_absence_flags(frame))
    family_columns=('putative_audited_family','putative_audited_family_new') if 'Review_status' in df else ('putative_audited_family_new','putative_audited_family')
    family_column=next((name for name in family_columns if name in df),None)
    if family_column is None:
        raise ValueError('The candidate sheet needs an audited family column.')
    if df.protein_id.isna().any() or df.protein_id.astype(str).str.strip().eq('').any():
        raise ValueError('The candidate sheet contains an empty protein ID.')
    df['sequence_id']=df.protein_id.astype(str)
    df['species']=df.Specie.replace({'Schistosoma curasoni':SPECIES['Scura']})
    df['family']=df[family_column].fillna('Unassigned')
    df['reviewed_family']=df.family
    df['catalogue_family']=df.family
    df['candidate_annotation']=df.protein_name.fillna(df.family)
    df['display_annotation']=df.candidate_annotation
    df['support_category']=support_state(df)
    df['audit_classification']=df.support_category.map({
        'specific supported':'Supported','broad supported':'Supported',
        'ambiguous':'Ambiguous','provisional':'Provisional','unresolved':'Unassigned',
    })
    df['status']=df.support_category
    df['architecture']=df.Pfam_architecture
    df['orthogroup']=df.Orthology_Orthogroup.fillna('')
    df['orthology_scope']=df.Orthology_HOG_status.fillna('Not recorded')
    df['source']=candidate_workbook(root).relative_to(root).as_posix()+' / '+CANDIDATE_SHEET
    for name,source in {'family_decision':'Final_conservation_selection',
                        'annotation_resolution':'subtype_supported_identity_level',
                        'annotation_notes':'annotation_note'}.items():
        if name not in df:df[name]=df[source] if source in df else pd.NA
    df['family_assignment_basis']=df.family_decision
    df['assignment_interpretation']=df.protein_name.fillna(df.family)
    df['module']=assign_modules(df,module_annotations(root,df.family))
    fallback=workbook_categories(df).where(df.module.eq(UNASSIGNED))
    df['module']=fallback.combine_first(df.module)
    df['module_basis']='Supported family functional category'
    df.loc[df.module.eq(UNASSIGNED),'module_basis']='No supported family-category assignment'
    df.loc[fallback.notna(),'module_basis']='Curated workbook tier or functional role'
    return df


def load_books(root):
    filenames = [candidate_workbook(root), *(Path(root) / path for path in (CDD_FILE, DIRECT_FILE, TOPOLOGY_FILE))]
    filenames.extend(path for path in (Path(root) / 'files').glob('*.xlsx') if not path.name.startswith('~$'))
    books = {p.relative_to(root).as_posix(): remove_absence_flags_book(pd.read_excel(p, sheet_name=None))
             for p in dict.fromkeys(filenames) if p.is_file()}
    for target in (CDD_FILE, DIRECT_FILE, TOPOLOGY_FILE):
        if target not in books:
            books[target] = books['files/' + Path(target).name]
    domains = books[CDD_FILE]
    if CDD_SHEET not in domains:
        raw = domains['atlas_staged_cdd_hits_deduplica']
        domains[CDD_SHEET] = raw.rename(columns={
            'protein_id':'sequence_id', 'cdd_accession':'accession', 'display_name':'short_name',
            'start_1based':'start', 'end_1based':'end'})
    return books


def remove_absence_flags_book(sheets):
    return {name: remove_absence_flags(frame) for name, frame in sheets.items()}


def load():
    books=load_books(ROOT)
    candidate_key=candidate_workbook(ROOT).relative_to(ROOT).as_posix()
    df=adapt_candidate_library(books[candidate_key][CANDIDATE_SHEET])
    topology=books[TOPOLOGY_FILE]['Topology_predictions'].drop_duplicates('protein_id').set_index('protein_id')
    for name,source in {'DeepLoc_2.1':'DeepLoc_Localizations','DeepTMHMM':'DeepTMHMM_summary','SignalP.v6.0':'SignalP_prediction'}.items():
        if source in topology:df[name]=df.sequence_id.map(topology[source])
    motifs=load_specific(ROOT)
    if motifs.empty and 'files/Motif_annotations.xlsx' in books:
        motifs=motif_rows(books['files/Motif_annotations.xlsx']['Motif_annotations'],'files/Motif_annotations.xlsx')
    motifs=motifs.loc[motifs.sequence_id.isin(df.sequence_id)].copy()
    df['motif_context_evidence']=df.sequence_id.map(motifs.groupby('sequence_id').reassessed_context_tier.agg(lambda x:' | '.join(sorted(set(x.dropna()))))).fillna('No additional motif information present in the current library')
    derived=refresh_derived(df,ROOT)
    df.attrs['library_refresh']=derived['provenance']
    df.attrs['library_storage_error']=derived['storage_error']
    if not derived['storage_error']:
        from curated_network import build_consensus
        from orthogroup_statistics import catalogue_statistics
        nodes,edges,_=build_consensus(df,derived['reference'])
        net=consensus_root(ROOT)
        exports={ROOT/'orthology'/ORTHOGROUP_EXPORT:catalogue_statistics(df),
                 net/CONSENSUS_EXPORTS['nodes']:nodes,net/CONSENSUS_EXPORTS['edges']:edges}
        try:
            for path,frame in exports.items():_write_changed(path,frame.to_csv(sep='\t',index=False,lineterminator='\n'))
        except OSError as error:
            df.attrs['library_storage_error']=str(error)
    sequences={};members=[];conflicts=[]
    def add_records(records,source):
        for key,seq in records.items():
            if key in sequences and sequences[key]!=seq: conflicts.append({'sequence_id':key,'source':source})
            else: sequences[key]=seq
            members.append({'sequence_id':key,'source':source,'length':len(seq)})
    for p in sorted((ROOT/'family_specific_candidate_fasta').rglob('*')):
        source=p.relative_to(ROOT).as_posix()
        if p.suffix.lower() in {'.fasta','.faa','.fa'}:add_records(fasta(p),source)
        if p.suffix.lower()=='.zip':
            with ZipFile(p) as archive:
                for entry in archive.namelist():
                    if Path(entry).suffix.lower() in {'.fasta','.faa','.fa'}:
                        add_records(fasta_records(archive.read(entry).decode('utf-8-sig')),source+'/'+entry)
    raw={sheet:frame for name,sheets in books.items() for sheet,frame in sheets.items() if 'candidate' not in name.lower()}
    return {'Adhesome candidates':df},books,motifs,sequences,pd.DataFrame(members),raw,{},conflicts

def intervals(text):
    return [(m.group(1), int(m.group(2)), int(m.group(3)))
            for m in re.finditer(r'([^;]+):(\d+)-(\d+)', str(text))]

def state_intervals(states):
    return [(m.group()[0], m.start()+1, m.end()) for m in re.finditer(r'(.)\1*', states)]

def fasta_export(ids, sequences):
    return ''.join(f'>{key}\n' + '\n'.join(sequences[key][i:i+80] for i in range(0, len(sequences[key]), 80)) + '\n'
                   for key in dict.fromkeys(ids) if key in sequences)
