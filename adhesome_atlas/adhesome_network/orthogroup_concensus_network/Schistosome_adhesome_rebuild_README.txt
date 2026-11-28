SCHISTO-ADHESOME ATLAS
Network library and offline downloads

Open the live Atlas at https://schistoadhesomeatlas.streamlit.app/.
Use Interactive hypothesis to explore the family map and simulator, or
Interactions to explore orthogroup consensus and evidence-weighted networks.

OFFLINE MAP AND SIMULATOR

Schistosome_adhesome_rebuilt.html.gz
  Extract the archive and open the HTML in a browser. Select a family to view
  its connections and associated candidate profiles.

schistosome_integrin_adhesome_hypothesis_simulator.html
  Open this file in a browser to compare schistosome and reference adhesion
  scenarios. For a simulation linked to a selected candidate and path, use
  Interactive hypothesis in the live Atlas.

NETWORK TABLES

atlas_consensus_orthogroup_nodes.tsv
  Orthogroup IDs, candidate membership counts, supported protein names, and
  functional classifications.

atlas_consensus_reference_edges.tsv
  Projected orthogroup pairs with mapped families, shared species, supporting
  candidate accessions, and reference evidence.

Schistosome_adhesome_family_inventory.csv
  Family counts by species, with supported protein counts and grades.

Schistosome_adhesome_candidate_node_members.csv
  Individual candidate records with accessions, family, orthogroup, domain
  architecture, localization predictions, and classification.

REFERENCE EVIDENCE

interactions.csv holds the curated metazoan reference interactions.
Schistosome_human_gene_family_crosswalk.csv maps reference genes to candidate
families. Schistosome_human_reference_family_edges.csv summarizes the reference
relationships and publications by family pair.

Projected orthogroup edges require supported family identities in a shared
species. For experimentally documented associations, use the Atlas Citations
page or the literature links in the candidate dossiers.

For analyses based on these files, record the repository commit, selected
accessions or orthogroups, and the filters used.
