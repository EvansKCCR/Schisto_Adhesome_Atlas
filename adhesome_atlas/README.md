# Schisto-Adhesome Atlas user guide

[Open the Atlas in your browser](https://schistoadhesomeatlas.streamlit.app/). The catalogue covers *Schistosoma haematobium*, *S. japonicum*, *S. mansoni*, *S. bovis*, *S. curassoni*, *S. intercalatum*, and *S. rodhaini*.

## Find a protein or family

- Use **Components → Candidate catalogue** to search annotations and filter by species, family, or classification. **Summary statistics** and **Summary graphs** compare protein names, functional roles, branches, and adhesome tiers. Choose the unresolved scope to review candidates with unresolved family identities.
- Open **Protein dossier** for an accession-level profile with Pfam and NCBI CDD domain architecture, motif context, topology, reference orthologues, sequence, and literature. Use **Motif explorer** to compare motif hits across proteins.
- Use **Orthology** to compare total and supported copies across species. Select an orthogroup to inspect its candidate members. **Phylogeny** provides family and orthogroup trees with annotated tips, branch support, and companion files where available.

## Explore interactions

| View | How to use it |
| --- | --- |
| **Interactive hypothesis** | Select a family to highlight its connections and open the associated candidate profiles. Pass a selected candidate and path to the [linked simulator](notes/README_adhesome_hypothesis_simulator.md). See the [interactive map guide](notes/README_schistosome_adhesome_interactive.md). |
| **Curated orthogroup consensus** | Explore family relationships projected from curated metazoan evidence. Open a node for its candidate membership or an edge for the supporting families, species, and references. |
| **Evidence-weighted Schistosoma adhesome** | Browse the spatial hypothesis by layer, then use **Candidate-pair network** or **Node and edge evidence** to inspect scored interactions and their evidence. |
| **STRING query & import** | Query STRING with a selected set of candidates or upload a STRING interaction table for topology and community analysis. |

Family support and candidate grade are recorded separately. A projected consensus edge requires supported family identities at both endpoints in a shared species. The edge record identifies the reference relationship and supporting candidate accessions.

## Download and cite

- Download filtered tables, network evidence, candidate memberships, and provenance from the corresponding view. Use **Figure downloads** in the sidebar to choose PNG or SVG for supported figures.
- Download the interactive map and linked simulator from **Interactive hypothesis**. The [network library guide](adhesome_network/orthogroup_concensus_network/Schistosome_adhesome_rebuild_README.txt) describes the repository snapshots.
- Browse **Source Library** for the [candidate workbook](files/main_library/adhesome_candidates_list.xlsx) and other source files. The [orthogroup statistics table](orthology/atlas_orthogroup_statistics.tsv) accompanies the workbook.
- For weighted nodes, edges and compartment counts, Source Library opens the current catalogue view and offers the stored evidence file separately. The reconciled tables retain the scored family and match flags where applicable. Use the spatial plot's download icon for a figure generated from the current blueprint.
- Refer to [Resource citations](notes/CITATIONS.md) and the Atlas **Citations** page when reporting results. Include the access date, repository commit when applicable, and the accessions or orthogroups used.

## Run a local copy

From the repository root in Linux or WSL, use Python 3.10 or later.

```bash
cd adhesome_atlas
python3 -m venv ~/.venvs/schisto-adhesome-atlas
source ~/.venvs/schisto-adhesome-atlas/bin/activate
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

Open [localhost on port 8501](http://127.0.0.1:8501/). To use another port, add `--server.port 8502` to the Streamlit command. For Streamlit Community Cloud, use `adhesome_atlas/app.py` as the entry point from the repository root.

For queries or corrections, use **Comments & feedback** or [contact the Atlas curator](mailto:evansasamoahadu@gmail.com).

To refresh the saved Atlas tables and standalone HTML after updating the source libraries, run `python maintenance_directories/rebuild_evidence.py` from the `adhesome_atlas` directory.
