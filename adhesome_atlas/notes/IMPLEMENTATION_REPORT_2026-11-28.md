# Atlas implementation report · 28 November 2026

The revised Atlas loads **9,338 distinct candidates, 812 audited family labels,
1,093 orthogroups and seven species**. Exact candidate IDs, names, family labels,
review statuses and orthogroup assignments agree with the revised workbook.
All 9,338 orthogroups agree with the candidate orthology report. Two source rows
spell *Schistosoma curassoni* with one “s”. The Atlas species field uses the
canonical spelling and the original workbook retains the source values.

The new **Interactions → Evidence-weighted Schistosoma adhesome** workspace
reads the supplied Mermaid blueprint and curated tables. It exposes **642
candidate nodes and 234 evidence records**, including 160 graph edges in
classes E1–E3 and 74 E4 records available through the evidence filter. The
510 context-filtered records come from the specific motif library. They attach
to 247 weighted candidates and to named requirements in the corresponding edge
templates. The interface retains the source evidence scores and separates
partial, supported and unassessed rule results. The same filtered graph supplies
centrality, strength and community analysis.

The existing consensus projection yields **1,093 nodes and 543 projected
pairs**. Independent reconstruction of each species network and their union
matched the displayed pairs and supporting candidate records. Explicit family
aliases connect the revised catalogue names to the underlying crosswalk and the
linked simulator. The existing simulator tests passed the deterministic
trajectories, control toggles, offline evidence display and reproducible exports.
A Chromium check opened the revised linked map, selected the ILK candidate
`Sman__Smp_079760` and verified that its profile remained visible with
mechanism M09 selected.

Streamlit checks opened all existing pages, including a fresh launch of the
interactive hypothesis and its linked HTML download. Tests also covered the
weighted graph and topology, the revised functional and audit tables, the
archived direct orthologue view and the offline STRING import analysis suite.

General motif workbook entries were verified byte for byte in 12 ZIP volumes.
The largest volume is 22.3 MB. The direct orthologue TSV and the 55.4 MB
standalone map were verified after gzip round trips. The map is 4.6 MB on disk
and opens through the Atlas as HTML. The FASTA ZIP preserves the sequence files
from the RAR and covers all 9,338 candidate IDs. The largest Atlas resource,
`families.zip`, is 23.3 MB. The 151 unpacked general workbooks, raw direct
orthologue TSV, RAR and raw generated HTML were removed after verifying their
replacements.

The Atlas removes “no experiment” absence flags from its adapted data and
generated views. Positive literature evidence and its scope remain available.
Exact tip matching, directory discovery, Newick and companion format checks,
empty phylogeny and synthetic additions were verified. When validated trees
arrive, matching dossiers and weighted endpoints expose their tree links or
paths alongside the existing evidence fields.

## Updated files

- **Application and paths** · `main/app.py`, `main/atlas_paths.py`, `main/data.py`, `main/motif_library.py`, `main/evidence_weighted.py`.
- **Catalogue and networks** · `main/candidate_profiles.py`, `main/curated_network.py`, `main/functional_categories.py`, `main/functional_categories_view.py`, `main/library_refresh.py`, `main/literature.py`, `main/orthology_explorer.py`, `main/phylogeny_view.py`, `main/linked_explorer.py`, `main/simulator.py`.
- **Maintenance and regression checks** · `maintenance_directories/pack_motif_library.py`, `maintenance_directories/rebuild_evidence.py`, `testing/test_consensus_projection.py`, `testing/test_family_phylogeny_formats.py`, `testing/test_layered_simulator.cjs`, `testing/test_linked_context.py`.
- **Data packages** · `files/motif_library/general/general-01.zip` through `general-12.zip` and `manifest.json.gz`, `family_specific_candidate_fasta/families.zip` and `orthology/adhesome_candidates_list/direct_orthologues.tsv.gz`.
- **Reference workbooks retained from the previous repository release** · `files/Schisto_adhesome_focused_literature_crosswalk.xlsx` and `files/Schisto_adhesome_functional_localization_summary.xlsx`.
- **Regenerated resources** · Candidate membership, family inventory, standalone map and simulator in `adhesome_network/orthogroup_concensus_network/`, registry tables and JSON in `data/literature/`, and the local refresh provenance.
- **Documentation** · `README.md` and this report.
