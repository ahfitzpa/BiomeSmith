"""Explore MGnify API v2 biome lineages, enforce DNA/RNA molecule type and list ENA runs.

Strictly excludes amplicon/16S work:
  --molecule dna -> MGnify 'metagenomic' / ENA 'WGS'
  --molecule rna -> MGnify 'metatranscriptomic' / ENA 'RNA-Seq'

Run directly:
    python -m biomesmith.drafter.mgnify --biome wastewater --molecule dna \\
        --exclude-subbiome "Industrial wastewater,Activated Sludge,Nutrient removal" \\
        --limit 10 --runs-out data/wastewater_dna_runs.tsv
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import httpx

from biomesmith.drafter.presets import BIOME_PRESETS

MGNIFY_API_V2 = "https://www.ebi.ac.uk/metagenomics/api/v2"
ENA_FILEREPORT_URL = "https://www.ebi.ac.uk/ena/portal/api/filereport"

MOLECULE_TO_MGNIFY_ASSAY = {
    "dna": "metagenomic",
    "rna": "metatranscriptomic",
}
MOLECULE_TO_ENA_STRATEGIES = {
    "dna": {"wgs", "wcs", "wga"},
    "rna": {"rna-seq", "other"},
}

STUDY_FIELDS = (
    "accession",
    "ena_accessions",
    "molecule_type",
    "experiment_types",
    "biome_lineage",
    "updated_at",
    "title",
)
RUN_FIELDS = (
    "study_accession",
    "ena_study",
    "run_accession",
    "molecule_type",
    "library_source",
    "library_strategy",
    "instrument_platform",
    "read_count",
    "biome_lineage",
)


def resolve_biome_lineage(biome_query: str) -> str:
    """Resolve a preset key (such as 'wastewater') or pass through an explicit MGnify lineage."""
    if biome_query.startswith("root:"):
        return biome_query
    preset = BIOME_PRESETS.get(biome_query.lower())
    if preset is None:
        valid_keys = ", ".join(sorted(BIOME_PRESETS))
        raise ValueError(
            f"Unknown biome '{biome_query}'. Pass a 'root:...' lineage or one of: {valid_keys}"
        )
    return preset.mgnify_lineage


def fetch_paginated_items(
    client: httpx.Client,
    endpoint: str,
    params: dict[str, str | int],
    max_items: int,
    page_size: int = 50,
) -> tuple[int, list[dict]]:
    """Fetch up to max_items from a paginated MGnify v2 '{count, items}' endpoint."""
    collected: list[dict] = []
    total_count = 0
    page = 1

    while len(collected) < max_items:
        batch_size = min(page_size, max_items - len(collected))
        response = client.get(
            f"{MGNIFY_API_V2}/{endpoint}/",
            params={**params, "page": page, "page_size": batch_size},
        )
        response.raise_for_status()
        payload = response.json()

        total_count = int(payload.get("count", 0))
        items = payload.get("items", [])
        if not items:
            break
        collected.extend(items)
        if len(collected) >= total_count:
            break
        page += 1

    return total_count, collected[:max_items]


def fetch_sub_biomes(
    client: httpx.Client, biome_lineage: str, max_biomes: int = 100
) -> tuple[int, list[dict]]:
    """Return all MGnify sub-biomes nested under biome_lineage."""
    return fetch_paginated_items(
        client, "biomes", {"biome_lineage": biome_lineage}, max_items=max_biomes
    )


def fetch_study_experiment_types(
    client: httpx.Client, study_accession: str, sample_analyses: int = 25
) -> list[str]:
    """Inspect a study's MGnify analyses to determine its assay/experiment types."""
    response = client.get(
        f"{MGNIFY_API_V2}/studies/{study_accession}/analyses/",
        params={"page": 1, "page_size": sample_analyses},
    )
    response.raise_for_status()
    items = response.json().get("items", [])
    types = {
        str(item["experiment_type"]).strip().lower()
        for item in items
        if item.get("experiment_type")
    }
    return sorted(types)


def is_lineage_excluded(lineage: str, excluded_subbiomes: tuple[str, ...]) -> bool:
    """Return True if any excluded sub-biome token appears inside the colon-delimited lineage."""
    lineage_lower = lineage.lower()
    return any(token.lower() in lineage_lower for token in excluded_subbiomes if token)


def fetch_filtered_studies(
    client: httpx.Client,
    biome_lineage: str,
    molecule_type: str = "dna",
    max_studies: int = 15,
    excluded_subbiomes: tuple[str, ...] = (),
    exact_biome: bool = False,
    max_scan: int = 80,
) -> tuple[int, list[dict]]:
    """Fetch MGnify studies matching biome rules and strictly matching dna or rna assay."""
    if molecule_type not in MOLECULE_TO_MGNIFY_ASSAY:
        raise ValueError(f"molecule_type must be 'dna' or 'rna' (got '{molecule_type}').")
    required_assay = MOLECULE_TO_MGNIFY_ASSAY[molecule_type]

    total_count, raw_studies = fetch_paginated_items(
        client, "studies", {"biome_lineage": biome_lineage}, max_items=max_scan
    )

    kept: list[dict] = []
    seen_accessions: set[str] = set()
    for study in raw_studies:
        if len(kept) >= max_studies:
            break
        acc = str(study.get("accession", ""))
        if not acc or acc in seen_accessions:
            continue
        seen_accessions.add(acc)
        study_lineage = (study.get("biome") or {}).get("lineage", "")
        if exact_biome and study_lineage != biome_lineage:
            continue
        if is_lineage_excluded(study_lineage, excluded_subbiomes):
            continue

        experiment_types = fetch_study_experiment_types(client, study["accession"])
        if required_assay not in experiment_types:
            continue

        enriched = dict(study)
        enriched["molecule_type"] = molecule_type
        enriched["experiment_types"] = [required_assay]
        kept.append(enriched)

    return total_count, kept


def fetch_ena_runs_for_study(
    client: httpx.Client,
    study: dict,
    molecule_type: str,
    max_runs_per_study: int = 2,
    min_reads: int = 100_000,
) -> list[dict[str, str]]:
    """Query ENA Portal API for non-amplicon runs and total spot counts in a study."""
    ena_accessions = study.get("ena_accessions") or []
    if not ena_accessions:
        return []
    # Prefer PRJ* BioProject accession when available; fall back to first ENA study ID.
    ena_study = next((a for a in ena_accessions if a.startswith("PRJ")), ena_accessions[0])
    expected_source = MOLECULE_TO_MGNIFY_ASSAY[molecule_type]
    allowed_strategies = MOLECULE_TO_ENA_STRATEGIES[molecule_type]

    response = client.get(
        ENA_FILEREPORT_URL,
        params={
            "accession": ena_study,
            "result": "read_run",
            "fields": "run_accession,library_source,library_strategy,instrument_platform,read_count",
            "format": "tsv",
        },
    )
    response.raise_for_status()

    runs: list[dict[str, str]] = []
    reader = csv.DictReader(response.text.splitlines(), delimiter="\t")
    for row in reader:
        if len(runs) >= max_runs_per_study:
            break
        source = (row.get("library_source") or "").strip().lower()
        strategy = (row.get("library_strategy") or "").strip().lower()
        read_count = int(row["read_count"]) if (row.get("read_count") or "").isdigit() else 0

        # Strictly reject amplicon libraries and runs too shallow for 250k-class subsampling.
        if strategy == "amplicon" or strategy not in allowed_strategies:
            continue
        if source and source != expected_source:
            continue
        if read_count < min_reads:
            continue

        runs.append(
            {
                "study_accession": str(study.get("accession", "")),
                "ena_study": ena_study,
                "run_accession": row["run_accession"].strip(),
                "molecule_type": molecule_type,
                "library_source": source.upper(),
                "library_strategy": strategy.upper(),
                "instrument_platform": (row.get("instrument_platform") or "").strip(),
                "read_count": str(read_count),
                "biome_lineage": (study.get("biome") or {}).get("lineage", ""),
            }
        )
    return runs


def format_study_row(study: dict) -> dict[str, str]:
    """Flatten one MGnify v2 study object into a single TSV-safe record."""
    clean_title = " ".join(str(study.get("title", "")).split())
    ena_ids = ",".join(study.get("ena_accessions") or [])
    exp_types = ",".join(study.get("experiment_types") or [])
    biome_lineage = (study.get("biome") or {}).get("lineage", "")
    return {
        "accession": str(study.get("accession", "")),
        "ena_accessions": ena_ids,
        "molecule_type": str(study.get("molecule_type", "")),
        "experiment_types": exp_types,
        "biome_lineage": biome_lineage,
        "updated_at": str(study.get("updated_at", "")),
        "title": clean_title,
    }


def write_tsv(rows: list[dict[str, str]], fieldnames: tuple[str, ...], output_path: Path) -> None:
    """Write rows to a UTF-8 LF TSV file."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="\n") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_studies_tsv(studies: list[dict], output_path: Path) -> None:
    """Write flattened MGnify study metadata to a UTF-8 LF TSV file."""
    write_tsv([format_study_row(s) for s in studies], STUDY_FIELDS, output_path)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Explore MGnify v2 biomes and list DNA/RNA shotgun runs (no 16S/amplicon)."
    )
    parser.add_argument("--biome", required=True, help="Preset key (such as wastewater) or 'root:...' lineage.")
    parser.add_argument("--molecule", required=True, choices=("dna", "rna"), help="Run molecule type.")
    parser.add_argument("--exclude-subbiome", default="", help="Comma-separated sub-biomes to exclude.")
    parser.add_argument("--exact-biome", action="store_true", help="Exclude all child sub-biomes.")
    parser.add_argument("--limit", type=int, default=10, help="Max qualifying studies to collect.")
    parser.add_argument("--max-scan", type=int, default=80, help="Max raw MGnify studies to inspect.")
    parser.add_argument("--runs-per-study", type=int, default=2, help="Max ENA runs per study.")
    parser.add_argument("--min-reads", type=int, default=250_000, help="Minimum spots per ENA run.")
    parser.add_argument("--out", type=Path, default=None, help="Optional TSV path for studies.")
    parser.add_argument("--runs-out", type=Path, default=None, help="Optional TSV path for ENA runs.")
    parser.add_argument("--timeout", type=float, default=20.0, help="HTTP timeout in seconds.")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    biome_lineage = resolve_biome_lineage(args.biome)
    excluded = tuple(x.strip() for x in args.exclude_subbiome.split(",") if x.strip())

    with httpx.Client(timeout=args.timeout) as client:
        _, studies = fetch_filtered_studies(
            client,
            biome_lineage,
            molecule_type=args.molecule,
            max_studies=args.limit,
            excluded_subbiomes=excluded,
            exact_biome=args.exact_biome,
            max_scan=args.max_scan,
        )
        all_runs: list[dict[str, str]] = []
        if args.runs_out is not None:
            for study in studies:
                all_runs.extend(
                    fetch_ena_runs_for_study(
                        client,
                        study,
                        molecule_type=args.molecule,
                        max_runs_per_study=args.runs_per_study,
                        min_reads=args.min_reads,
                    )
                )

    print(f"Biome: {biome_lineage} | Molecule: {args.molecule.upper()} | Studies: {len(studies)}")
    for study in studies:
        row = format_study_row(study)
        print(f"  {row['accession']}  {row['biome_lineage']}  |  {row['title'][:65]}")

    if args.out is not None:
        write_studies_tsv(studies, args.out)
        print(f"Saved studies -> {args.out}")
    if args.runs_out is not None:
        write_tsv(all_runs, RUN_FIELDS, args.runs_out)
        print(f"Saved {len(all_runs)} ENA runs -> {args.runs_out}")


if __name__ == "__main__":
    main()
