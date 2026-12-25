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

atlas_consensus_orthogroup_nodes.tsv.gz
  Orthogroup membership, current candidate annotations and candidate-specific
  assessments. Linked weighted node evidence records the scored family and
  its match to the catalogue.

atlas_consensus_reference_edges.tsv.gz
  Curated reference relationships, mechanism requirements and same-species
  candidate-pair assessments. Where the candidate IDs, species and mechanism
  template agree, records link to weighted edges and feature evidence.

  Use the two compressed tables together. Their shared source contract and
  validation_summary.json identify the assessment and reconciliation inputs.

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

The default network displays relationships with at least one eligible
same-species candidate pair under the curated mechanism assessment. Weighted
scores provide separate evidence for the linked pair. For experimentally
documented associations, use Citations or the candidate dossier literature.

For analyses based on these files, record the repository commit, selected
accessions or orthogroups, and the filters used.
