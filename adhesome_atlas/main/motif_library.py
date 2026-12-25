"""Read positional motif screens and family-specific evidence separately."""

import gzip
from collections import defaultdict
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

import pandas as pd

from atlas_paths import compressed_path

GENERAL = 'files/motif_library/general'
SPECIFIC = 'files/motif_library/specific'
CANDIDATE_FEATURE_FILE = 'files/motif_library/candidate_function_motif_catalytic.csv'
CANDIDATE_FEATURE_SECTIONS = {
    'Context-supported locus': ('Context-supported loci', 'context_supported_loci'),
    'Ordered signatures in one domain': ('Ordered catalytic signatures', 'ordered_catalytic_signatures'),
    'Context-matched, provisional': ('Provisional findings', 'provisional_findings'),
}
CANDIDATE_FEATURE_FIELDS = [
    'candidate_id', 'candidate_name', 'species', 'audited_family', 'orthogroup', 'motif',
    'rule_id', 'evidence_type', 'evidence_tier', 'motif_sequence', 'start_aa', 'end_aa',
    'motif_context', 'domain_context', 'ordered_signature_set', 'probable_function',
    'interpretation_limit', 'literature_url', 'evidence_source',
]
EVOLUTIONARY_REPORT = 'evolutionary_motifs.tsv'
ALIASES = {
    'sequence_id': ('protein_id',), 'motif_id': ('rule_id',),
    'motif_function': ('feature', 'motif_name'),
    'representative_peptide': ('residues', 'peptide'),
    'source_ELM_classes': ('source_class_ids',),
    'reassessed_context_tier': ('context_status', 'candidate_tier'),
    'context_explanation': ('required_context', 'functional_hypothesis'),
    'topology': ('predicted_topology_segment',),
    'overlapping_domains': ('matched_domains',),
}


def load_candidate_features(root):
    """Read the curated library with its reported evidence tiers and locus metadata."""
    path = compressed_path(Path(root) / CANDIDATE_FEATURE_FILE)
    if not path.is_file():
        return None
    frame = pd.read_csv(path, encoding='utf-8-sig', dtype=str, keep_default_na=False)
    if missing := set(CANDIDATE_FEATURE_FIELDS).difference(frame):
        raise ValueError(f'{path.name} is missing {", ".join(sorted(missing))}.')
    for field in ('candidate_id', 'species', 'audited_family', 'evidence_tier'):
        frame[field] = frame[field].str.strip()
    unknown = set(frame.evidence_tier).difference(CANDIDATE_FEATURE_SECTIONS)
    if unknown:
        raise ValueError(f'{path.name} contains unrecognized evidence tiers: {", ".join(repr(tier) for tier in sorted(unknown))}.')
    if frame[['candidate_id', 'species', 'audited_family']].eq('').any().any():
        raise ValueError(f'{path.name} needs a candidate, species and family for each record.')
    return frame


def motif_rows(frame, source):
    frame = frame.copy()
    for name, alternatives in ALIASES.items():
        if name not in frame:
            original = next((column for column in alternatives if column in frame), None)
            frame[name] = frame[original] if original else ''
    for name in ('motif_name', 'motif_label', 'peptide', 'candidate_tier',
                 'context_state', 'functional_hypothesis'):
        if name not in frame:
            origin = {'peptide':'representative_peptide', 'candidate_tier':'reassessed_context_tier',
                      'context_state':'reassessed_context_tier', 'functional_hypothesis':'context_explanation'}
            frame[name] = frame[origin.get(name, 'motif_function')]
    frame['source'] = source
    return frame


def specific_files(root, report='context_filtered.tsv'):
    folder = Path(root) / SPECIFIC
    return [path for group in sorted(folder.iterdir()) if group.is_dir()
            if (path := compressed_path(group / report)).is_file()] if folder.is_dir() else []


def load_specific(root):
    frames = []
    for path in specific_files(root):
        frame = pd.read_csv(path, sep='\t', keep_default_na=False, dtype=str)
        required = {'protein_id', 'rule_id', 'feature', 'evaluation_status', 'context_status'}
        if missing := required.difference(frame):
            raise ValueError(f'{path.name} is missing {", ".join(sorted(missing))}')
        frames.append(motif_rows(frame, path.relative_to(root).as_posix()))
    return pd.concat(frames, ignore_index=True) if frames else motif_rows(pd.DataFrame(), SPECIFIC)


VERIFIED_FIELDS = ['rule_id', 'feature', 'start', 'end', 'residues', 'context', 'source']
CATALYTIC_FIELDS = ['rule_id', 'feature', 'domain', 'signatures', 'context_status', 'source']


def verified_profile_evidence(root, candidates, specific):
    """Collect context-checked loci and in-domain signatures for the selected accessions."""
    from atlas_paths import WEIGHTED_LIBRARY
    from library_refresh import family_key

    current = candidates.set_index('sequence_id').family.map(family_key).to_dict()
    loci = {}
    citations = defaultdict(set)
    signatures = {}
    for row in specific.to_dict('records') if specific is not None else ():
        pid, rule = row['sequence_id'], row.get('rule_id', '')
        if pid not in current:
            continue
        if row.get('context_status') in {'context_supported', 'context_verified'} and row.get('residues'):
            key = (pid, rule, str(row['start']), str(row['end']), row['residues'])
            loci[key] = (row['feature'], row.get('required_context', ''))
            citations[key].add(row['source'])
        if row.get('catalytic_signature_status') != 'ordered_signatures_supported':
            continue
        for observation in json.loads(row.get('component_signature_evidence') or '[]'):
            domain = observation['domain']
            if domain.get('sequence_verified') is not True:
                continue
            sites = observation['signatures']
            if not sites or not all(domain['start'] <= site['start'] <= site['end'] <= domain['end'] for site in sites):
                continue
            site_text = '; '.join(f"{site['rule_id']} {site['start']}–{site['end']}" for site in sites)
            key = (pid, rule, site_text)
            # Overlapping CDD models can describe the same catalytic sites.
            rank = (domain.get('hit_type') == 'specific', float(domain.get('bitscore', 0)))
            if key not in signatures or rank > signatures[key][0]:
                signatures[key] = (rank, {'sequence_id':pid, 'rule_id':rule, 'feature':row['feature'],
                    'domain':f"{domain['name']} ({domain['accession']}, {domain['start']}–{domain['end']})",
                    'signatures':site_text, 'context_status':row['context_status'], 'source':row['source']})

    folder = Path(root) / WEIGHTED_LIBRARY
    ledger, nodes = [compressed_path(folder / name) for name in ('edge_feature_evidence.csv', 'weighted_node_library.csv')]
    if ledger.is_file() and nodes.is_file():
        scored = pd.read_csv(nodes, usecols=lambda field: field in {'protein_id','Scored family','putative_audited_family'},
                             dtype=str, keep_default_na=False).set_index('protein_id')
        scored_family = scored.get('Scored family', scored.get('putative_audited_family'))
        if scored_family is not None:
            matches = {pid for pid, name in scored_family.items() if pid in current and family_key(name) == current[pid]}
            features = pd.read_csv(ledger, usecols=lambda field: field in {'protein_id','Edge_ID','Requirement','motif_loci'},
                                   dtype=str, keep_default_na=False)
            fields = {'protein_id','Edge_ID','Requirement','motif_loci'}
            if fields <= set(features):
                for row in features[features.protein_id.isin(matches) & features.motif_loci.ne('')].itertuples(index=False):
                    for site in json.loads(row.motif_loci):
                        if site['state'] != 'context_supported_endpoint_feature' or not site.get('peptide'):
                            continue
                        key = (row.protein_id, row.Requirement, str(site['start']), str(site['end']), site['peptide'])
                        context = '; '.join(dict.fromkeys(record['basis'] for record in site.get('export_records', []) if record.get('basis')))
                        loci.setdefault(key, (row.Requirement, context))
                        citations[key].add(f'{ledger.relative_to(root).as_posix()} · {row.Edge_ID}')

    motifs = [{'sequence_id':pid, 'rule_id':rule, 'feature':loci[key][0], 'start':start, 'end':end,
               'residues':residues, 'context':loci[key][1], 'source':'; '.join(sorted(citations[key]))}
              for key in sorted(loci) for pid,rule,start,end,residues in (key,)]
    return (pd.DataFrame(motifs, columns=['sequence_id', *VERIFIED_FIELDS]),
            pd.DataFrame([value[1] for value in signatures.values()], columns=['sequence_id', *CATALYTIC_FIELDS]))


def load_evolutionary(root):
    required = ('protein_id', 'parent_rule_id', 'variant_id', 'locus_id', 'start_aa',
                'end_aa', 'evaluation_status', 'motif_conservation_status')
    frames = []
    for path in specific_files(root, EVOLUTIONARY_REPORT):
        frame = pd.read_csv(path, sep='\t', keep_default_na=False, dtype=str)
        if missing := set(required).difference(frame):
            raise ValueError(f'{path.relative_to(root).as_posix()} is missing {", ".join(sorted(missing))}')
        frame['sequence_id'] = frame['protein_id']
        frame['source'] = path.relative_to(root).as_posix()
        frames.append(frame)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=['sequence_id', *required])


def general_inventory(root):
    folder = Path(root) / GENERAL
    manifest = folder / 'manifest.json.gz'
    if manifest.is_file():
        with gzip.open(manifest, 'rt', encoding='utf-8') as stream:
            data = json.load(stream)
    else:
        data = {'members': {}, 'protein_index': {}}
    data['unpacked'] = sorted(path.name for path in folder.glob('*.xlsx') if not path.name.startswith('~$'))
    return data


def general_members(inventory, protein=None):
    names = inventory['members'] if protein is None else inventory['protein_index'].get(protein, [])
    return sorted((set(names) | set(inventory['unpacked'])) - {'index.xlsx'})


def read_general(root, inventory, name, protein=None):
    folder = Path(root) / GENERAL
    if name in inventory['unpacked']:
        frame = pd.read_excel(folder / name, sheet_name=0)
    else:
        with ZipFile(folder / inventory['members'][name]) as archive:
            frame = pd.read_excel(BytesIO(archive.read(name)), sheet_name=0)
    if protein is not None:
        frame = frame.loc[frame.sequence_id.eq(protein)]
    return motif_rows(frame, f'{GENERAL}/{name}')
