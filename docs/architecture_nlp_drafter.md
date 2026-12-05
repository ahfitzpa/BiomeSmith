# Design Note: Literature-Assisted Biome Composition Drafting

Empirical repositories such as EMBL-EBI MGnify provide reproducible multi-study baselines for cellular taxa, yet they frequently omit viral targets, host-to-microbe ratios in unenriched tissues (such as shellfish digestive glands) and wet-lab matrix notes (inhibitors, nucleic acid fragmentation or host depletion efficiency). This document outlines the planned v0.2 extension combining empirical run discovery with open-access full-text literature retrieval from Europe PMC.

## Limitations of abstract-only literature mining

Naive text extraction over PubMed abstracts fails for three reasons in environmental metagenomics:
1. Quantitative taxonomic abundance tables rarely appear in abstracts; they are reported in Results sections, tables or public archives.
2. Most environmental microbiome surveys use 16S rRNA amplicon sequencing, which excludes viruses, host nucleic acids and microeukaryotes. Mixing 16S proportions with total shotgun or virome profiles without assay separation produces invalid compositions.
3. Unconstrained text extraction introduces synonym drift across SILVA, GTDB and NCBI Taxonomy as well as unverified abundance values.

## Planned five-stage pipeline

```mermaid
flowchart TD
    A["Biome query and molecule type\n(such as river water, RNA)"] --> B["1. Ontology mapping\n(ENVO + MGnify lineage)"]
    B --> C1["2A. Empirical backbone\nMGnify v2 + ENA + Kraken2/MMseqs2"]
    B --> C2["2B. Open-access literature\nEurope PMC REST API\n(JATS fullTextXML + tables)"]
    C1 --> D["3. Assay-type tagging\n(shotgun DNA / RNA-seq / virome / 16S)"]
    C2 --> D
    D --> E["4. Structured extraction\n(schema-constrained JSON with PMCID/DOI provenance)"]
    E --> F["5. Deterministic validation\n- NCBI Taxonomy TaxID check\n- Kingdom fraction normalisation\n- Assay-gap warnings\n- RefSeq availability check"]
    F --> G["Draft recipe.yaml for manual review"]
```

### Stage 1: Environment ontology and biome mapping

Free-text environment labels are mapped to canonical ENVO identifiers (via the EBI OLS4 API) and MGnify biome lineages:
- Freshwater river or lake: `root:Environmental:Aquatic:Freshwater`
- Wastewater: `root:Engineered:Wastewater`
- Coastal seawater: `root:Environmental:Aquatic:Marine`
- Shellfish / molluscs: `root:Host-associated:Mollusca`
- Soil: `root:Environmental:Terrestrial:Soil`
- Human gut: `root:Host-associated:Human:Digestive system:Large intestine:Fecal`

### Stage 2: Dual empirical and open-access retrieval

- **Empirical backbone:** Stratified random subsampling of DNA or RNA shotgun runs discovered via MGnify and ENA, classified with Kraken2 (`PlusPFP`) or MMseqs2 to establish multi-kingdom median and IQR abundances.
- **Open-access full-text retrieval:** Stratified Europe PMC queries (`OPEN_ACCESS:y`) targeting shotgun metagenomics, viromes and host-background papers separately. Full-text JATS XML (`/rest/{PMCID}/fullTextXML`) is parsed to extract only Methods, Results and `<table-wrap>` tables.

### Stage 3: Assay-type tagging

Each retrieved source is tagged deterministically as `shotgun_dna`, `metatranscriptome_rna`, `virome_enriched`, `16s_amplicon` or `18s_its_amplicon` alongside extraction notes (filtration, PEG precipitation, nuclease treatment or host depletion). This prevents amplicon percentages from being treated as total-nucleic-acid fractions.

### Stage 4: Schema-constrained synthesis

Retrieved tables and Methods/Results excerpts are parsed into the `BiomeRecipe` JSON schema. Every extracted taxon and kingdom fraction is required to carry a `source_id` (PMID, PMCID or MGnify study accession) and a short verbatim evidence note. Where quantitative data are absent, entries are flagged for manual review rather than imputed silently.

### Stage 5: Deterministic validation and auditing

Pure Python validation runs before writing `recipe.yaml`:
1. Resolve taxon names against NCBI Taxonomy (`taxid`, `rank` and lineage) and reject unresolvable entries.
2. Verify RefSeq or GenBank assembly availability via the NCBI Datasets API.
3. Audit kingdom totals and assay coverage, emitting explicit warnings where viral or host fractions rely on enriched or amplicon studies.

## Validation biomes

Development and benchmarking focus initially on two contrasting environmental matrices:
1. **Municipal wastewater influent (`wastewater_influent.yaml`):** Multi-kingdom sewage matrix combining sewer and faecal bacteria, abundant dsDNA bacteriophages (crAssphage), plant dietary indicator virus (PMMoV) and low-abundance human enteric RNA viruses.
2. **Shellfish digestive tissue (`shellfish_digestive_tissue.yaml`):** High host-background matrix (>90% bivalve nucleic acids) with marine commensals (*Vibrio*, *Pseudoalteromonas*) and trace bioaccumulated enteric viruses such as norovirus GII.
