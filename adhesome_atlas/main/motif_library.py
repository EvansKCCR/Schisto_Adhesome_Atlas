"""Read positional motif screens and family-specific evidence separately."""

import gzip
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

import pandas as pd

from atlas_paths import compressed_path

GENERAL = 'files/motif_library/general'
SPECIFIC = 'files/motif_library/specific'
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
