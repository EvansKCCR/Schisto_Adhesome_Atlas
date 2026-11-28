import gzip
from pathlib import Path

MAIN_LIBRARY = 'files/main_library'
CANDIDATE_WORKBOOK = f'{MAIN_LIBRARY}/adhesome_candidates_list.xlsx'
CONSENSUS_LIBRARY = 'adhesome_network/orthogroup_concensus_network'
WEIGHTED_LIBRARY = 'adhesome_network/evidence_based_weighted'


def consensus_root(root):
    path = Path(root) / CONSENSUS_LIBRARY
    return path if path.is_dir() else Path(root) / 'adhesome_network'


def candidate_workbook(root):
    path = Path(root) / CANDIDATE_WORKBOOK
    return path if path.is_file() else Path(root) / 'files/adhesome_candidates_list.xlsx'


def compressed_path(path):
    path = Path(path)
    if path.is_file():
        return path
    zipped = path.with_suffix(path.suffix + '.gz')
    return zipped if zipped.is_file() else path


def read_text_asset(path):
    path = compressed_path(path)
    if path.suffix == '.gz':
        with gzip.open(path,'rt',encoding='utf-8') as stream:
            return stream.read()
    return path.read_text(encoding='utf-8')

def phylogeny_root(root):
    matches=[p for p in Path(root).iterdir() if p.is_dir() and p.name.casefold()=='phylogeny']
    if len(matches)>1: raise ValueError('Both Phylogeny and phylogeny exist; keep one data directory.')
    return matches[0] if matches else Path(root)/'Phylogeny'
