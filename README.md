<p align="center">
  <img src="docs/assets/biomesmith_logo.png" alt="BiomeSmith logo" width="220" />
</p>

<h1 align="center">BiomeSmith</h1>

<p align="center">
  <strong>Recipe-driven ground-truth biome and metagenomic sample simulator</strong><br />
  <em>Version <code>0.1.0</code> (unified CLI with 42 offline unit tests)</em>
</p>

---

## Overview

Validation of new sequencing workflows and bioinformatic pipelines requires ground-truth datasets to establish accuracy, precision and recall, particularly in challenging environmental matrices with low-abundance targets. In practice, mock community benchmarks are often assembled on an ad-hoc basis, or tools are evaluated on real biological datasets where the true taxonomic composition is unknown and performance is judged only against previous software versions.

BiomeSmith standardises the construction of biome-specific synthetic communities from public metagenomic and metatranscriptomic data. A user selects a target environment (such as municipal wastewater, river water, coastal seawater, shellfish digestive tissue, soil or human gut) and specifies the nucleic acid type (`dna` or `rna`, excluding 16S and amplicon libraries). BiomeSmith queries EMBL-EBI MGnify and ENA to identify suitable runs, generates a stratified random block subsampling plan across multiple independent studies (10 runs of 250,000 reads each, giving 2.5 million pooled reads) and ingests whole-read taxonomic reports from Kraken2 v2.1.x (with multi-kingdom databases such as `PlusPFP`), Bracken or MMseqs2. These profiles are aggregated into a validated `recipe.yaml` file with optional rare-tail weighting and controlled pathogen spike-ins.

Once a recipe is finalised, BiomeSmith resolves and downloads reference genomes from NCBI Datasets and RefSeq into a local lockfile (`recipe.lock.json`), applies molecule filtering and host depletion, writes a ground-truth manifest (`simulation_plan.tsv`) and formats the abundance tables, TOML profiles and execution scripts required by downstream read simulators (InSilicoSeq for Illumina, Badread for Oxford Nanopore and Icarust for real-time R10.4.1 Readfish adaptive sampling). This workflow reduces the logistical burden of sourcing reference assemblies and preparing taxonomic abundance profiles across niche biomes, providing a reproducible foundation for method benchmarking.

```mermaid
flowchart LR
    A["1. Biome + DNA/RNA\n(MGnify v2 + ENA / SRA)"] --> B["2. Stratified Subsampler\n(10 runs x 250k blocks)"]
    B --> C["3. External Classifier\n(Kraken2 PlusPFP / MMseqs2)"]
    C --> D["4. Multi-Run Aggregator\n(pooled mean + rare tail + spike-ins)"]
    D --> R["recipe.yaml"]
    R --> E["5. NCBI Genome Fetcher\n(-> recipe.lock.json)"]
    E --> F["6. Simulation Planner\n(-> simulation_plan.tsv)"]
    F --> G["7. External Simulators\nInSilicoSeq | Badread | Icarust"]
```

---

## Installation

BiomeSmith is written for Linux and HPC environments (Windows and macOS are supported for planning, recipe validation, genome resolution and offline testing).

```bash
git clone https://github.com/ahfitzpa/biomesmith.git
cd biomesmith

python -m venv .venv
source .venv/bin/activate        # Windows PowerShell: .venv\Scripts\Activate.ps1
pip install -e ".[dev]"

# Verify installation (42 offline unit tests, no network access required)
PYTHONPATH=src python -m unittest discover -s tests -v
biomesmith --help
```

A single Conda or Mamba environment file (`environment.yml`) is also provided for Linux and HPC clusters to install BiomeSmith alongside `sra-tools`, `kraken2`, `bracken`, `insilicoseq` and `badread`:

```bash
mamba env create -f environment.yml
conda activate biomesmith
```

External bioinformatics tools can alternatively be loaded via cluster modules (see Dependencies and compute).

---

## Curated empirical recipes

Six uncapped multi-kingdom profiles derived from pooled public shotgun metagenomes and metatranscriptomes (classified with Kraken2 `PlusPFP-16`, requiring at least 20% cross-run prevalence) are bundled under `recipes/curated/`, alongside compact hand-curated starter recipes under `recipes/examples/`:

| Recipe | Molecule | Pooled runs | Taxa | Dominant taxa |
|---|---|---:|---:|---|
| `recipes/curated/wastewater_dna.yaml` | DNA | 9 | 5,180 | *Acidovorax temperans*, *Segatella copri*, *Sphaerotilus sulfidivorans* |
| `recipes/curated/human_gut_dna.yaml` | DNA | 10 | 1,216 | *Bacteroides fragilis*, *Bacteroides uniformis*, *Phocaeicola vulgatus* |
| `recipes/curated/water_kefir_dna.yaml` | DNA | 10 | 744 | *Saccharomyces cerevisiae*, *Lacticaseibacillus paracasei*, *Liquorilactobacillus hordei* |
| `recipes/curated/seawater_rna.yaml` | RNA | 10 | 3,998 | *Candidatus Pelagibacter*, *Thalassiosira pseudonana*, *Micromonas commoda* |
| `recipes/curated/soil_rna.yaml` | RNA | 10 | 4,783 | *Thauera*, *Oscillatoria nigro-viridis*, *Methylobacter* |
| `recipes/curated/shellfish_rna.yaml` | RNA | 10 | 408 | *Crassostrea gigas* (host), *Henningerozyma blattae*, *Cryptomonas paramecium* |

Users who prefer smaller benchmark communities can re-aggregate with `--top-n 50` (or subset any curated recipe) before running `biomesmith fetch`.

---

## Quickstart

### Starting from a curated starter recipe

Starter recipes can be validated, resolved against NCBI RefSeq and compiled into InSilicoSeq and Badread execution scripts directly:

```bash
# 1. List built-in biome presets and validate a recipe
biomesmith list-biomes
biomesmith validate recipes/examples/wastewater_influent.yaml

# 2. Resolve and fetch NCBI genomes into a reproducible lockfile
#    Pass --resolve-only for a dry run, or --max-genome-mb 50 / --local-override on local machines
biomesmith fetch \
  --recipe recipes/examples/wastewater_influent.yaml \
  --genomes-dir genomes \
  --lock-out data/wastewater.lock.json \
  --resolve-only

# 3. Write the ground-truth manifest and simulator scripts
biomesmith plan \
  --recipe recipes/examples/wastewater_influent.yaml \
  --lock data/wastewater.lock.json \
  --backend insilicoseq \
  --out-dir data/sim_wastewater_illumina

biomesmith plan \
  --recipe recipes/examples/wastewater_influent.yaml \
  --lock data/wastewater.lock.json \
  --backend badread \
  --out-dir data/sim_wastewater_ont

# 4. Generate an R10.4.1 Icarust TOML profile for real-time Readfish adaptive sampling
#    Either directly via --backend icarust, or from any existing simulation_plan.tsv:
biomesmith plan \
  --recipe recipes/examples/wastewater_influent.yaml \
  --lock data/wastewater.lock.json \
  --backend icarust \
  --out-dir data/sim_wastewater_icarust

biomesmith icarust \
  --plan data/sim_wastewater_ont/simulation_plan.tsv \
  --out-dir data/sim_wastewater_icarust \
  --pore-type R10 --mean-read-length 4000 --position MS00001 --resolve-paths
```

### Drafting an empirical biome from MGnify and Kraken2 or MMseqs2

```bash
# 1. Identify DNA (or RNA) classic wastewater runs (excludes 16S/amplicon and industrial sub-biomes)
biomesmith discover \
  --biome wastewater --molecule dna \
  --exclude-subbiome "Industrial wastewater,Activated Sludge,Nutrient removal" \
  --limit 10 --runs-out data/wastewater_dna_runs.tsv

# 2. Generate a stratified random block subsampling script (10 runs x 250k reads = 2.5M pooled reads)
biomesmith subsample \
  --runs-tsv data/wastewater_dna_runs.tsv \
  --max-runs 10 --reads-per-run 250000 --blocks 10 --seed 42 \
  --script-out data/subsample_wastewater_dna.sh

# 3. Execute subsample_wastewater_dna.sh and Kraken2 or MMseqs2 on Linux/HPC, then parse each report
biomesmith parse-report \
  --report data/ERR1101751.kreport --sample-id ERR1101751 \
  --molecule dna --rank S --out data/reports/ERR1101751.tsv

# 4. Pool parsed reports into a validated recipe.yaml (uncapped by default; pass --top-n to subset)
biomesmith aggregate \
  --reports data/reports/*.tsv --biome wastewater --molecule dna \
  --min-prevalence 0.2 \
  --spike-in "Norovirus GII:122929:viruses:ssRNA+:0.0001" \
  --out recipes/drafts/wastewater_dna_consensus.yaml
```

---

## Input and output notes

| Stage | CLI subcommand | Primary inputs | Primary outputs |
|---|---|---|---|
| Discovery | `biomesmith discover` | `--biome`, `--molecule dna\|rna`, `--exclude-subbiome` | `*_runs.tsv` (`study_accession`, `run_accession`, `read_count`, `library_strategy`) |
| Subsampling | `biomesmith subsample` | `*_runs.tsv`, `--max-runs`, `--reads-per-run`, `--blocks`, `--seed` | Portable Linux/HPC shell script calling `fastq-dump -N/-X` |
| Report parsing | `biomesmith parse-report` | Kraken2 `--report`, MMseqs2 `*_report` or Bracken `-o` TSV with `--molecule` | Nine-column TSV (`sample_id`, `kingdom`, `taxid`, `clade_reads`, `relative_abundance`) |
| Aggregation | `biomesmith aggregate` | Multiple parsed report TSVs with optional `--rare-tail-*` and `--spike-in` | Schema-validated `recipe.yaml` |
| Genome retrieval | `biomesmith fetch` | `recipe.yaml` with optional `--local-override TAXID=/path/to/ref.fa` | Cached `genomes/*.fna` and `recipe.lock.json` (`genome_length_bp`, `gc_fraction`, `sha256`) |
| Simulation planning | `biomesmith plan` | `recipe.yaml`, `recipe.lock.json` and `--backend insilicoseq\|badread\|icarust` | `simulation_plan.tsv`, `iss_abundance.tsv`, `icarust_profile.toml` and runner `.sh` scripts |
| Readfish adapter | `biomesmith icarust` | `simulation_plan.tsv` and cached `genomes/*.fna` with `--pore-type R10\|R9` | `icarust_profile.toml` (`[[sample]]` integer weights) and `run_icarust.sh` |

Additional conventions:
- Abundance calculations use `read_fraction` mode only, in line with read-based Kraken2 and MMseqs2 outputs.
- All generated TSV files and shell scripts are written in UTF-8 with LF line endings.
- Large data directories (`data/`, `genomes/`, `outputs/`) and lockfiles (`*.lock.json`) are excluded via `.gitignore` so only code and YAML recipes enter version control.

---

## Dependencies, external tools and compute

### Python package

BiomeSmith requires Python `>= 3.10`, `pydantic>=2.0`, `pyyaml>=6.0`, `httpx>=0.27` and `typer>=0.12`. Memory overhead is below 200 MB because FASTA metrics and contig lengths are streamed line by line.

### External bioinformatics tools (Linux / HPC)

Only tools required for the stages being executed need to be installed:

| External tool | Stage | Typical RAM | Disk footprint | Notes |
|---|---|---|---|---|
| SRA Toolkit (`fastq-dump`) | Subsampling (`subsample_*.sh`) | < 2 GB | ~0.5–2 GB per 10x250k pool | Byte-range slicing avoids downloading full multi-GB archives |
| Kraken2 v2.1.x and Bracken | Whole-biome classification | 160–200 GB (`PlusPFP`) or 16 GB (`PlusPFP-16`) | 16–200 GB database | Use `--memory-mapping` on fast NVMe when RAM is limited; `PlusPFP` covers bacteria, archaea, viruses, fungi, protozoa, plants and human |
| MMseqs2 (`easy-taxonomy`) | Protein-level classification | 32–128 GB | 50–150 GB (UniRef50/90) | Slower than Kraken2, with higher sensitivity for divergent RNA viruses |
| InSilicoSeq (`iss`) | Illumina paired-end simulation | 4–16 GB | ~1–5 GB per 1M read pairs | Supports `novaseq`, `hiseq` and `miseq` profiles |
| Badread | ONT DNA/cDNA simulation | 4–16 GB | ~1–10 GB per run | Models R10.4.1 error profiles, Q-scores and ONT chimeras |
| Icarust (`LooseLab/Icarust`) | Real-time ONT Readfish adaptive sampling | 8–32 GB | ~1–20 GB per run (POD5/FAST5) | Accepts `genomes/*.fna` directly with `pore_type = "R10"` for R10.4.1 DNA/cDNA |
| Reference assemblies | `fetch_genomes.py` | < 100 MB (streamed) | 5–50 MB per microbe; 0.6–3.1 GB per eukaryotic host | Use `--local-override 9606=/path/to/GRCh38.fa` on shared clusters to reuse host assemblies |

---

## Supported and planned scope

| Supported in `v0.1.0` | Planned or out of scope |
|---|---|
| Strict separation of DNA (`metagenomic`/`WGS`) and RNA (`metatranscriptomic`/`RNA-Seq`) runs | 16S, 18S and ITS amplicon workflows (excluded from biome drafting) |
| Multi-kingdom tracking across bacteria, archaea, viruses, fungi and host/eukaryotes | Molar or genome-copy abundance input mode (`read_fraction` only in `v0.1.0`) |
| Ingestion of Kraken2, MMseqs2 (`*_report`) and Bracken outputs | Europe PMC open-access literature drafter for host and matrix priors (`docs/architecture_nlp_drafter.md`) |
| Unified `biomesmith` CLI covering all pipeline stages (`discover`, `subsample`, `parse-report`, `aggregate`, `fetch`, `plan`, `icarust`, `validate`) | ART (`art_illumina`) and Squigulator (ONT direct RNA `rna004`) adapters |
| Built-in biome presets (`wastewater`, `shellfish`, `river`, `lake`, `seawater`, `soil`, `human_gut`, `milk_kefir` and `water_kefir`) and six curated empirical recipes | Additional curated empirical packs (such as river, lake and milk kefir) |
| InSilicoSeq (Illumina), Badread (ONT) and Icarust (real-time R10.4.1 Readfish) runner generation | ART (`art_illumina`) and Squigulator (ONT direct RNA `rna004`) adapters |
| Molecule filtering, host depletion, Zipfian rare-tail allocation and pathogen spike-ins | NCBI SRA STAT cloud SQL backend; targeted *in silico* PCR simulation (implemented separately in [MockPCR](https://github.com/ahfitzpa/mockpcr)) |

---

## Limitations and troubleshooting

BiomeSmith is intended for comparative benchmarking and standardised test-set preparation rather than reproducing the full biochemical complexity of a specific wet-lab kit. In `v0.1.0`, abundances are handled strictly as read fractions rather than molar copy numbers, and taxonomic backbones inherit the reference-database blind spots of the upstream classifier (such as Kraken2 or MMseqs2).

Common operational issues:
- **NCBI HTTP 429 rate limits:** Export a free NCBI API key (`export NCBI_API_KEY="..."`) before calling `fetch_genomes.py`. API keys should never be committed to the repository.
- **Large host reference downloads:** Pass `--max-genome-mb 50` during local testing, or reuse an existing cluster assembly with `--local-override 9606=/scratch/refs/GRCh38.fa`.
- **Zero depth (`0.00x`) reported for viruses in `simulation_plan.tsv`:** This occurs only when planning from a `--resolve-only` lockfile, as E-utilities `esearch` returns viral accessions without sequence lengths. Running `fetch_genomes.py` without `--resolve-only` populates exact viral lengths from downloaded FASTA files.
- **Multi-contig assemblies in InSilicoSeq:** Generate `iss_abundance.tsv` after downloading FASTA files so that each taxon fraction is distributed across its contigs proportionally to contig length.
- **Sparse RNA studies in MGnify for niche environments:** Metatranscriptomic studies are less common than DNA metagenomes in MGnify. Increase `--max-scan 200` or supply local Kraken2 or MMseqs2 reports directly to `parse_reports.py`.

---

## Frequently asked questions

**Why subsample 10 runs at 250,000 stratified random blocks rather than downloading one complete run?**
Pooling across 10 independent runs captures cross-study variance (median and IQR) instead of a single laboratory's profile. Stratified block sampling avoids Illumina flow-cell tile bias associated with taking the leading reads of a FASTQ, downloads roughly 1–5% of each archive and still provides 2.5 million pooled reads (a 95% binomial detection floor near $1.2 \times 10^{-6}$).

**Why are MGnify SSU taxonomy tables not used as the primary abundance source?**
MGnify `taxonomy_abundances_SSU` tables classify only ribosomal SSU reads (16S and 18S) extracted from shotgun data. As such, viruses are absent, fungi and host fractions are underrepresented and taxonomy strings vary across MGnify pipeline releases. BiomeSmith therefore uses MGnify and ENA for structured biome and run discovery while relying on whole-read classifiers (Kraken2 or MMseqs2) for multi-kingdom composition.

**How are low-abundance targets handled below the subsampling detection floor?**
Random subsampling reliably characterises the empirical backbone down to approximately $10^{-4}$–$10^{-5}$. Below that threshold, long-tail alpha diversity can be retained with `--rare-tail-taxa`, and trace targets can be injected at exact proportions using `--spike-in` (such as `Norovirus GII:122929:viruses:ssRNA+:0.0001`).

**Is a 200 GB Kraken2 database required to simulate a biome?**
No. A local Kraken2 or MMseqs2 database is required only when building a new empirical profile from raw reads. Users starting from a curated `recipe.yaml` or from existing laboratory taxonomy reports can run BiomeSmith on a standard workstation.

**Can existing laboratory Kraken2, Bracken or MMseqs2 reports be imported?**
Yes. Passing existing reports directly into `parse_reports.py` and `aggregate_reports.py` produces a validated `recipe.yaml` matching that sample background, which can then be modified with custom spike-ins or host depletion parameters.

---

## Contributing and licence

- Coding conventions and testing checks: [CONTRIBUTING.md](CONTRIBUTING.md)
- Licence: MIT ([LICENSE](LICENSE))
