"""Regenerate the checked-in evidence exports and standalone Atlas views."""

from pathlib import Path
import gzip
import hashlib
import json
import sys

import pandas as pd

ATLAS_ROOT=Path(__file__).resolve().parents[1]
for directory in (ATLAS_ROOT/'main',ATLAS_ROOT/'branding'):
    location=str(directory)
    if location not in sys.path:sys.path.insert(0,location)

from candidate_profiles import candidate_map_html, profile_payload, strip_candidate_profiles
from atlas_paths import WEIGHTED_LIBRARY, candidate_workbook, consensus_root, read_text_asset
from data import ROOT, catalogue_motifs, load_books, load_catalogue, with_motif_context
from evidence_weighted import (COMPARTMENT_INVENTORY, CURRENT_EDGE_SCORE, CURRENT_FEATURE_SCORE,
                               CURRENT_NODE_SCORE, EDGE_FILE, FEATURE_FILE, NODE_FILE, PAIR_SCORE,
                               build_weighted_network, compartment_inventory, feature_evidence, protein_mask)
from library_refresh import _write_changed, refresh_family_html
from literature import CROSSWALK, MODEL_DIR, build_registry, tsv, write_registry
from research_priorities import load_brief, load_programme_brief, priority_trace, programme_trace
from simulator import SIMULATOR_FILE, simulator_html

def weighted_exports(candidates, motifs):
    folder = ROOT / WEIGHTED_LIBRARY
    inputs = [folder / name for name in (NODE_FILE, EDGE_FILE, FEATURE_FILE)]
    if not all(path.is_file() for path in inputs):
        return
    nodes, edges, _ = build_weighted_network(ROOT, candidates, motifs)
    hashes = {path.relative_to(ROOT).as_posix():hashlib.sha256(path.read_bytes()).hexdigest()
              for path in [*inputs, candidate_workbook(ROOT)]}
    features = feature_evidence(ROOT, tuple(hashes.items()))
    features = features[features.Edge_ID.isin(edges.Edge_ID)]
    _write_changed(folder/COMPARTMENT_INVENTORY, compartment_inventory(nodes,edges).to_csv(index=False,lineterminator='\n'))
    if not (CURRENT_NODE_SCORE in nodes and {CURRENT_EDGE_SCORE, PAIR_SCORE} <= set(edges)
            and {CURRENT_FEATURE_SCORE, 'feature_state'} <= set(features)):
        print('Compartment inventory refreshed. The stored evidence uses an earlier scoring schema.')
        return
    proteins = protein_mask(nodes)
    report = {
        'scope':'Full weighted library reconciled to active catalogue IDs',
        'inputs_sha256':hashes,
        'nodes':len(nodes), 'candidate_proteins':int(proteins.sum()),
        'pathway_entities':int((~proteins).sum()), 'edges':len(edges),
        'features':len(features), 'feature_states':features.feature_state.value_counts().to_dict(),
        'edge_classes':edges['Evidence class'].value_counts().to_dict(),
        'feature_records_by_endpoint':features.Endpoint.value_counts().to_dict(),
        'assessed_feature_records_by_endpoint':features[features[CURRENT_FEATURE_SCORE].notna()].Endpoint.value_counts().to_dict(),
        'scored_proteins':int(nodes.loc[proteins,CURRENT_NODE_SCORE].count()),
        'scored_edges':int(edges[CURRENT_EDGE_SCORE].count()),
        'pair_scored_edges':int(edges[PAIR_SCORE].count()),
        'reassigned_scored_candidates':int((~nodes['Catalogue family matches scored family']).sum()),
        'excluded_catalogue_missing_nodes':nodes.attrs['stale_nodes'],
        'excluded_incident_edges':nodes.attrs['stale_edges'],
    }
    _write_changed(folder/'validation_summary.json',json.dumps(report,indent=2,ensure_ascii=False)+'\n')
    print(f"Weighted library: {len(nodes):,} nodes, {len(edges):,} edges and {len(features):,} feature records.")


def main():
    print('Reading the candidate and evidence workbooks.', flush=True)
    books = load_books(ROOT)
    candidates, _ = load_catalogue(ROOT, books)
    motifs = catalogue_motifs(candidates, ROOT, books=books)
    candidates = with_motif_context(candidates, motifs)
    print('Refreshing the literature and priority exports.', flush=True)
    registry = build_registry(ROOT, candidates, books[CROSSWALK])
    brief_path = ROOT/'notes/Target_prioritization.md'
    brief = load_programme_brief(brief_path.read_text(encoding='utf-8-sig'))
    trace = (programme_trace(brief, candidates, registry) if brief else
             priority_trace(load_brief(brief_path), candidates, registry))
    write_registry(ROOT, registry)
    _write_changed(ROOT/MODEL_DIR/'priority_reference_trace.tsv', tsv(trace))
    weighted_exports(candidates, motifs)

    print('Refreshing the standalone map and simulator.', flush=True)
    catalogue_map = consensus_root(ROOT)/'Schistosome_adhesome_rebuilt.html'
    template = strip_candidate_profiles(read_text_asset(catalogue_map))
    html = refresh_family_html(template, candidates, ROOT, registry)
    html = candidate_map_html(html, profile_payload(candidates, books, motifs, literature=registry))
    simulator = consensus_root(ROOT)/Path(SIMULATOR_FILE).name
    simulation_html = simulator_html(simulator, candidates, registry)

    encoded = html.encode('utf-8')
    archive = catalogue_map.with_suffix('.html.gz')
    output = archive if len(encoded) >= 25_000_000 else catalogue_map
    if output == archive:
        packed = gzip.compress(encoded,mtime=0)
        if len(packed) >= 25_000_000:
            raise ValueError('The compressed standalone map exceeds the upload budget.')
        _write_changed(output, packed)
        if gzip.decompress(output.read_bytes()) != encoded:
            raise ValueError('The compressed standalone map failed lossless verification.')
        catalogue_map.unlink(missing_ok=True)
    else:
        _write_changed(output, encoded)
        archive.unlink(missing_ok=True)
    _write_changed(simulator, simulation_html)
    print(f"{len(candidates):,} records, {candidates.sequence_id.nunique():,} proteins, "
          f"{len(registry['references'])} studies, {len(registry['protein_links'])} scoped links, "
          f"{len(registry['interactions'])} interaction records, {len(trace)} priority trace rows.")
    print(f"Standalone map {output.stat().st_size:,} bytes on disk. Simulator {simulator.stat().st_size:,} bytes.")


if __name__ == '__main__':
    # Use object strings for bulk exports that repeatedly group and serialize text.
    with pd.option_context('future.infer_string', False):
        main()
