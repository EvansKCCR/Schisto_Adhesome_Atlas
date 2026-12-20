"""Presentation-only consolidation of catalogue and motif evidence tables."""
import json
import re

import pandas as pd


IDENTIFIERS = ('sequence_id', 'protein_id', 'Protein_ID')
CANDIDATE_ALIASES = (
    IDENTIFIERS, ('species', 'Specie'),
    ('family', 'putative_audited_family', 'reviewed_family', 'catalogue_family'),
    ('candidate_annotation', 'protein_name', 'display_annotation', 'assignment_interpretation'),
    ('orthogroup', 'Orthology_Orthogroup'), ('orthology_scope', 'Orthology_HOG_status'),
    ('architecture', 'Pfam_architecture'),
    ('family_decision', 'family_assignment_basis', 'Final_conservation_selection'),
    ('annotation_resolution', 'subtype_supported_identity_level'),
    ('family_support_level', 'support_category', 'status'),
    ('DeepLoc_2.1', 'DeepLoc_Localizations'), ('DeepTMHMM', 'DeepTMHMM_summary'),
    ('SignalP.v6.0', 'SignalP_prediction'),
)
MOTIF_ALIASES = (
    IDENTIFIERS, ('motif_id', 'rule_id', 'library_id'),
    ('motif_function', 'feature', 'motif_name', 'motif_label'),
    ('representative_peptide', 'residues', 'peptide'),
    ('reassessed_context_tier', 'context_status', 'candidate_tier', 'context_state'),
    ('context_explanation', 'required_context', 'functional_hypothesis'),
    ('source_ELM_classes', 'source_class_ids'), ('topology', 'predicted_topology_segment'),
    ('overlapping_domains', 'matched_domains'),
)
DOMAIN_ALIASES = (IDENTIFIERS, ('accession', 'cdd_accession'),
                  ('short_name', 'display_name', 'domain_name'),
                  ('start', 'start_1based'), ('end', 'end_1based'))

_EMPTY_TEXT = {'', '[]', '{}', '<na>', 'nan', 'null'}
_COMMENT_TAG = re.compile(r'^(?:\s*(?:\[\s*(?:comment|warning)\s*\]\s*[:–-]?|'
                          r'(?:comment|warning)(?:\s+tag)?\s*:)\s*)+', re.I)


def field_key(name):
    name = re.sub(r'(?<=[a-z0-9])(?=[A-Z])', '_', str(name))
    return re.sub(r'[^a-z0-9]+', '_', name.casefold()).strip('_')


def hidden_field(name):
    key = field_key(name)
    tokens = set(key.split('_'))
    return (bool(re.search(r'(?:^|_)stage_?1(?:_|$)', key))
            or bool(tokens & {'comment', 'comments', 'warning', 'warnings'})
            or key in {'annotation_note', 'annotation_notes', 'notes', 'note',
                       'family_hypothesis_tags', 'family_hypothesis_count'})


def empty_mask(series):
    """Use genuine missing values and empty containers, retaining 0 and False."""
    empty = series.isna()
    if pd.api.types.is_object_dtype(series.dtype) or pd.api.types.is_string_dtype(series.dtype):
        empty |= series.astype('string').str.strip().str.casefold().isin(_EMPTY_TEXT)
    return empty


def _collapse_aliases(frame, names):
    existing = [name for name in names if name in frame]
    retained = []
    for alias in existing:
        for preferred in retained:
            left, right = frame[preferred], frame[alias]
            left_empty, right_empty = empty_mask(left), empty_mask(right)
            overlap = ~left_empty & ~right_empty
            # Different annotations can be meaningful, even when the headers are
            # similar. Only coalesce values that agree wherever both are recorded.
            equal = left[overlap].astype('string').str.strip().eq(right[overlap].astype('string').str.strip())
            if not equal.all():
                continue
            if (left_empty & ~right_empty).any():
                frame[preferred] = left.astype(object).where(~left_empty, right)
            frame = frame.drop(columns=alias)
            break
        else:
            retained.append(alias)
    return frame


def _unique_headers(frame):
    """Resolve duplicated workbook headers without discarding conflicting cells."""
    seen = set()
    columns = []
    for column in frame.columns:
        name = column
        suffix = 1
        while name in seen:
            name = f'{column}.{suffix}'
            suffix += 1
        seen.add(name)
        columns.append(name)
    frame.columns = columns
    groups = {}
    for column in columns:
        key = field_key(column)
        base = re.sub(r'\.\d+$', '', str(column))
        if base in seen:
            key = field_key(base)
        groups.setdefault(key, []).append(column)
    for fields in groups.values():
        frame = _collapse_aliases(frame, fields)
    return frame


def _compact_value(value):
    if not isinstance(value, str):
        return value
    value = _COMMENT_TAG.sub('', value)
    if value.strip() in ('[]', '{}'):
        return ''
    if not value.startswith(('[', '{')):
        return value
    try:
        parsed = json.loads(value)
    except (ValueError, TypeError):
        return value
    return _format_structured(parsed)


def _format_structured(value):
    if isinstance(value, dict):
        if {'accession', 'start', 'end'} <= value.keys():
            return _domain_hit(value)
        return '; '.join(f'{key.replace("_", " ")}: {_format_structured(item)}' for key, item in value.items()
                         if not hidden_field(key))
    if isinstance(value, list):
        return '; '.join(_format_structured(item) for item in value)
    return '' if value is None else _COMMENT_TAG.sub('', str(value))


def _domain_hit(hit):
    name = hit.get('name') or hit['accession']
    details = [str(hit['accession']), f'{hit["start"]}–{hit["end"]}']
    if hit.get('hit_type'):
        details.append(str(hit['hit_type']))
    if hit.get('evalue') is not None:
        details.append(f'E={hit["evalue"]:.3e}' if isinstance(hit['evalue'], (float, int)) else f'E={hit["evalue"]}')
    if hit.get('sequence_verified') is not None:
        details.append('sequence verified' if hit['sequence_verified'] is True else
                       'sequence unverified' if hit['sequence_verified'] is False else str(hit['sequence_verified']))
    if hit.get('incomplete') not in (None, '', '-'):
        details.append(f'incomplete: {hit["incomplete"]}')
    return f'{name} ({"; ".join(details)})'


def project_evidence(frame, *, compact=False):
    """Create a clean display copy; all originals remain available to analysis and export."""
    shown = _unique_headers(frame.copy())
    shown = shown.loc[:, [column for column in shown if not hidden_field(column)]]
    fields = set(shown)
    motif = bool(fields & {'motif_function', 'motif_name', 'parent_rule_id'}) or {'rule_id', 'feature'} <= fields
    candidate = bool(fields & {'putative_audited_family', 'candidate_annotation', 'display_annotation'})
    domain = bool(fields & {'cdd_accession', 'accession'}) and bool(fields & {'short_name', 'display_name', 'domain_name'})
    if motif:
        aliases = MOTIF_ALIASES
        if 'catalogue_family' in shown:
            aliases += (('catalogue_family', 'family'),)
        if 'catalogue_species' in shown:
            aliases += (('catalogue_species', 'species'),)
    elif candidate:
        aliases = CANDIDATE_ALIASES
    elif domain:
        aliases = DOMAIN_ALIASES
        shown = shown.drop(columns=['atlas_status'], errors='ignore')
    else:
        aliases = (IDENTIFIERS,)
    for group in aliases:
        shown = _collapse_aliases(shown, group)

    if compact:
        for column in shown:
            if pd.api.types.is_object_dtype(shown[column].dtype) or pd.api.types.is_string_dtype(shown[column].dtype):
                shown[column] = shown[column].map(_compact_value)
    else:
        for column in shown:
            if pd.api.types.is_object_dtype(shown[column].dtype) or pd.api.types.is_string_dtype(shown[column].dtype):
                shown[column] = shown[column].map(lambda value: _COMMENT_TAG.sub('', value) if isinstance(value, str) else value)
    if not shown.empty:
        shown = shown.loc[:, [column for column in shown if not empty_mask(shown[column]).all()]]
    return shown


MOTIF_CONTEXT_FIELDS = (
    'sequence_id', 'protein_id', 'catalogue_species', 'species', 'catalogue_family', 'family',
    'candidate_annotation', 'catalogue_candidate_annotation', 'orthogroup',
    'motif_id', 'rule_id', 'parent_rule_id', 'motif_function', 'feature', 'motif_name', 'variant_id',
    'representative_peptide', 'matched_sequence', 'residues', 'peptide', 'start', 'end',
    'start_aa', 'end_aa', 'occurrence_count', 'evidence_class', 'evaluation_status',
    'reassessed_context_tier', 'context_status', 'candidate_tier', 'context_filter_status',
    'confidence', 'observed_component_score', 'evaluated_fraction', 'motif_conservation_status',
    'scoring_eligible', 'structural_context_status', 'topology', 'domain_or_topology_region',
)
MOTIF_KEYS = ('sequence_id', 'protein_id', 'motif_id', 'rule_id', 'parent_rule_id', 'variant_id',
              'start', 'end', 'start_aa', 'end_aa', 'site_group_id', 'locus_id')


def motif_tables(frame):
    """Separate compact locus/evaluation columns from the detailed supporting evidence."""
    shown = project_evidence(frame, compact=True)
    primary = [column for column in MOTIF_CONTEXT_FIELDS if column in shown]
    remainder = [column for column in shown if column not in primary]
    keys = [column for column in MOTIF_KEYS if column in shown]
    detail = keys + [column for column in remainder if column not in keys]
    return shown[primary], shown[detail] if remainder else shown.iloc[:, :0]
