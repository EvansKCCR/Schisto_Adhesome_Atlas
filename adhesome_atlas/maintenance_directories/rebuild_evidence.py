"""Regenerate the checked-in evidence exports and standalone Atlas views."""

from pathlib import Path
import gzip
import sys

ATLAS_ROOT=Path(__file__).resolve().parents[1]
for directory in (ATLAS_ROOT/'main',ATLAS_ROOT/'branding'):
    location=str(directory)
    if location not in sys.path:sys.path.insert(0,location)

from candidate_profiles import candidate_map_html, profile_payload
from atlas_paths import consensus_root, read_text_asset
from data import ROOT, load
from library_refresh import _write_changed, refresh_family_html
from literature import CROSSWALK, MODEL_DIR, build_registry, tsv, write_registry
from research_priorities import load_brief, priority_trace
from simulator import SIMULATOR_FILE, simulator_html


def main():
    cohorts, books, motifs, *_ = load()
    candidates = cohorts['Adhesome candidates']
    registry = build_registry(ROOT, candidates, books[CROSSWALK])
    brief = load_brief(ROOT/'notes/Target_prioritization.md')
    trace = priority_trace(brief, candidates, registry)

    catalogue_map = consensus_root(ROOT)/'Schistosome_adhesome_rebuilt.html'
    html = refresh_family_html(read_text_asset(catalogue_map), candidates, ROOT, registry)
    html = candidate_map_html(html, profile_payload(candidates, books, motifs, literature=registry))
    simulator = consensus_root(ROOT)/Path(SIMULATOR_FILE).name
    simulation_html = simulator_html(simulator, candidates, registry)

    write_registry(ROOT, registry)
    _write_changed(ROOT/MODEL_DIR/'priority_reference_trace.tsv', tsv(trace))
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
    main()
