# Resource citations

## Schistosome integrin structure and ligand compatibility

Adu EA, Owoloye A, Shakela N et al. (2026). **Computational structural analysis of *Schistosoma* integrins supports Smα1/Smβ1 as an RGD-compatible receptor candidate.** *BMC Genomics*. The comparative modelling study prioritized Smα1/Smβ1 for RGD-compatible engagement and retained Smα3/Smβ1 as a plausible receptor pair. [Publisher article](https://link.springer.com/article/10.1186/s12864-026-13429-9)

## Experimental schistosome integrin-adhesome evidence

Gelmedin V et al. (2017). **Evidence for Integrin – Venus Kinase Receptor 1 Alliance in the Ovary of Schistosoma mansoni Females Controlling Cell Survival.** *PLOS Pathogens*, 13(1), e1006147. [doi:10.1371/journal.ppat.1006147](https://doi.org/10.1371/journal.ppat.1006147).

The atlas annotates the *S. mansoni* ILK–PINCH–Nck2 assembly as experimentally supported by heterologous co-expression, co-immunoprecipitation and deletion analysis. This evidence supports complex association, rather than every pairwise direct contact or every predicted homologue across the three species.

These references acknowledge the databases and methods relevant to the atlas. Publication years do not specify the release used in an individual analysis. Preserve release numbers, accession IDs, query settings and run dates from the original outputs when reporting results.

## STRING

[STRING 12.5 resource link used by this atlas](https://version-12-5.string-db.org/).

Szklarczyk D et al. (2025). **The STRING database in 2025: protein networks with directionality of regulation.** *Nucleic Acids Research*. [Publication](https://pubmed.ncbi.nlm.nih.gov/39558183/).

Used by the user-initiated STRING query/import workspace and its evidence channels. The default consensus network uses the curated metazoan reference library. The resource URL is retained as requested; the exported TSV files do not independently establish their STRING release. STRING associations are not automatically direct physical interactions.

[STRING API documentation](https://string-db.org/help/api/) defines the identifier-mapping, functional/physical network TSV, SVG and high-resolution PNG query parameters used by the Interactions query/import workspace. Live requests are pinned to STRING 12.5 and their parameters, response hashes, timestamps and unresolved identifiers are preserved in downloadable provenance.

[STRING's official sequence-search implementation](https://github.com/meringlab/string-mcp/blob/master/server.py) defines `POST /api/json/similarity_search` with original amino-acid FASTA and species parameters. The Atlas calls this STRING endpoint directly; no MCP server or AI service is required. Its returned alignment identity, E-value, bitscore and representative identifiers are retained for sequence-to-STRING mapping. [STRING sequence-search help](https://string-db.org/help/getting_started/) describes sequence-based searches in the web interface.

## ELM

[Eukaryotic Linear Motif resource](http://elm.eu.org/).

Kumar M et al. (2024). **ELM—the Eukaryotic Linear Motif resource—2024 update.** *Nucleic Acids Research*, 52(D1), D442–D455. [doi:10.1093/nar/gkad1058](https://doi.org/10.1093/nar/gkad1058).

Reference for ELM classes and motif interpretation. Sequence-pattern matches in this atlas remain candidate motifs, not validated binding sites.

## UniProt

[UniProt](https://www.uniprot.org/).

The UniProt Consortium (2025). **UniProt: the Universal Protein Knowledgebase in 2025.** *Nucleic Acids Research*, 53(D1), D609–D617. [doi:10.1093/nar/gkae1010](https://doi.org/10.1093/nar/gkae1010). [Official citation guidance](https://www.uniprot.org/help/publications).

Protein sequence, accession and functional-reference resource.

## InterPro

[InterPro](https://www.ebi.ac.uk/interpro/).

Blum M et al. (2025; published online 2024). **InterPro: the protein sequence classification resource in 2025.** *Nucleic Acids Research*. [doi:10.1093/nar/gkae1082](https://doi.org/10.1093/nar/gkae1082). [Official citation guidance](https://interpro-documentation.readthedocs.io/en/latest/citing.html).

Reference for integrated protein-family and domain classification. An InterPro citation does not imply that a new InterProScan analysis was run by the atlas.

## NCBI CDD and Batch CD-Search

[NCBI Conserved Domain Database](https://www.ncbi.nlm.nih.gov/Structure/cdd/cdd.shtml).

Wang J et al. (2023). **The conserved domain database in 2023.** *Nucleic Acids Research*, 51(D1), D384–D388. [doi:10.1093/nar/gkac1096](https://doi.org/10.1093/nar/gkac1096).

The library hit files identify Batch CD-Search. Its recommended additional references are:

- Marchler-Bauer A, Bryant SH (2004). **CD-Search: protein domain annotations on the fly.** *Nucleic Acids Research*, 32(Web Server issue), W327–W331. [Publication](https://pubmed.ncbi.nlm.nih.gov/15215404/).
- Marchler-Bauer A et al. (2011). **CDD: a Conserved Domain Database for the functional annotation of proteins.** *Nucleic Acids Research*, 39(Database issue), D225–D229. [doi:10.1093/nar/gkq1189](https://doi.org/10.1093/nar/gkq1189).

[NCBI citation instructions](https://www.ncbi.nlm.nih.gov/Structure/cdd/docs/cdd_publications.html).

## SignalP 6.0

[SignalP 6.0 server and citation](https://services.healthtech.dtu.dk/services/SignalP-6.0/).

Teufel F et al. (2022). **SignalP 6.0 predicts all five types of signal peptides using protein language models.** *Nature Biotechnology*. [doi:10.1038/s41587-021-01156-3](https://doi.org/10.1038/s41587-021-01156-3).

Method reference for library signal-peptide and cleavage-site predictions.

## DeepLoc 2.1

[DeepLoc 2.1 server and citation](https://services.healthtech.dtu.dk/services/DeepLoc-2.1/).

Ødum MT et al. (2024). **DeepLoc 2.1: multi-label membrane protein type prediction using protein language models.** *Nucleic Acids Research*, 52(W1), W215–W220. [doi:10.1093/nar/gkae237](https://doi.org/10.1093/nar/gkae237).

Method reference for library subcellular-localization and membrane-type predictions.

## DeepTMHMM

[DeepTMHMM server and citation](https://services.healthtech.dtu.dk/services/DeepTMHMM-1.0/).

Hallgren J et al. (2022). **DeepTMHMM predicts alpha and beta transmembrane proteins using deep neural networks.** *bioRxiv*, preprint. [doi:10.1101/2022.04.08.487609](https://doi.org/10.1101/2022.04.08.487609).

Method reference for library transmembrane-topology predictions. The official tool name is DeepTMHMM (the requested “DeepTMHH” refers to this tool). The reference above is the preprint recommended by the tool's server.

## WormBase ParaSite

[WormBase ParaSite](https://parasite.wormbase.org/).

Howe KL, Bolt BJ, Shafie M, Kersey P, Berriman M (2017). **WormBase ParaSite—a comprehensive resource for helminth genomics.** *Molecular and Biochemical Parasitology*, 215, 2–10. [doi:10.1016/j.molbiopara.2016.11.005](https://doi.org/10.1016/j.molbiopara.2016.11.005). [Official citation guidance](https://parasite.wormbase.org/info/about/publications.html).

Helminth genome and gene-model reference resource. Report the actual WBPS release and assembly accession used for each proteome separately.

## Topological clustering

Bader GD, Hogue CWV (2003). **An automated method for finding molecular complexes in large protein interaction networks.** *BMC Bioinformatics*, 4, 2. [doi:10.1186/1471-2105-4-2](https://doi.org/10.1186/1471-2105-4-2). Basis for MCODE core-density weighting, seed growth, fluff and haircut.

Van Dongen S (2008). **Graph Clustering Via a Discrete Uncoupling Process.** *SIAM Journal on Matrix Analysis and Applications*, 30(1), 121–141. [doi:10.1137/040608635](https://doi.org/10.1137/040608635). Basis for MCL stochastic expansion and inflation. The Atlas provides a bounded NumPy implementation with explicit pruning, convergence and extraction settings, rather than invoking the external MCL executable.

Clauset A, Newman MEJ, Moore C (2004). **Finding community structure in very large networks.** *Physical Review E*, 70, 066111. [doi:10.1103/PhysRevE.70.066111](https://doi.org/10.1103/PhysRevE.70.066111). Basis for the NetworkX greedy-modularity community analysis.

## SMART

[SMART](https://smart.embl.de/) · [Query scripting FAQ](https://smart.embl.de/faq.cgi).

Letunic I, Bork P. SMART resource reference recommended by the current server: *Nucleic Acids Research*, [doi:10.1093/nar/gkaf1023](https://doi.org/10.1093/nar/gkaf1023).

Protein dossier links use SMART's protein (`ID`), domain (`DOMAIN`) and architecture (`identical` / `similar`) GET queries. Its sequence form and WSL script query the original protein by `SEQUENCE` POST; the script uses `TEXTONLY=1` and job polling as documented in SMART's official batch example. This external lookup does not alter the atlas's original Pfam/CDD domain calls. Architecture figures can be exported through SMART's viewer.

## Nanoscale adhesion architecture and mechanotransduction

Kanchanawong P et al. (2010). **Nanoscale architecture of integrin-based cell adhesions.** *Nature*, 468, 580–584. [doi:10.1038/nature09621](https://doi.org/10.1038/nature09621). Reference basis for the integrin-signalling, force-transduction and actin-regulation schematic; it does not establish schistosome nanoscale coordinates.

del Rio A et al. (2009). **Stretching single talin rod molecules activates vinculin binding.** *Science*, 323, 638–641. [doi:10.1126/science.1162912](https://doi.org/10.1126/science.1162912). Reference basis for force-exposed talin binding sites and vinculin recruitment.


## Curated metazoan reference interaction library

The active reference evidence is retained verbatim in `adhesome_network/interactions.csv`, with Source, Target, Effect, Type, PMID and data_source columns. The family crosswalk and aggregated family-edge CSV preserve the mapping scope and source PMIDs. The Interactions evidence table and CSV downloads provide the exact references supporting each projected orthogroup relationship. These library references, rather than removed preloaded STRING exports, underpin the default consensus graph.
