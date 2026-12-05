"""Fetch MGnify study-level taxonomic abundance TSVs and convert to long format.

Reads filtered study accessions from mgnify.py, downloads and caches each study's
full-resolution taxonomic abundance matrix from EMBL-EBI FTP and converts raw
per-sample read counts into a tidy TSV for R or Python analysis.

Run directly:
    python -m biomesmith.drafter.mgnify_abundances \\
        --studies-tsv data/wastewater_metagenomic_studies.tsv \\
        --cache-dir data/cache/mgnify \\
        --out data/wastewater_abundances_long.tsv
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path
from typing import Iterator

import httpx

MGNIFY_API_V2 = "https://www.ebi.ac.uk/metagenomics/api/v2"
LONG_FIELDS = (
    "study_accession",
    "sample_run",
    "experiment_types",
    "pipeline_file",
    "taxonomy",
    "read_count",
    "relative_abundance",
)
VERSION_PATTERN = re.compile(r"v(\d+(?:\.\d+)?)", re.IGNORECASE)


def read_studies_tsv(studies_tsv: Path) -> list[dict[str, str]]:
    """Load study records written by mgnify.py."""
    with studies_tsv.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def extract_pipeline_version(filename: str) -> float:
    """Parse pipeline version (such as 'v5.0' -> 5.0) to prefer the newest MGnify release."""
    match = VERSION_PATTERN.search(filename)
    return float(match.group(1)) if match else 0.0


def select_taxonomy_download(downloads: list[dict]) -> dict | None:
    """Pick the highest-resolution, newest taxonomic abundance TSV for a study.

    Excludes phylum-only summaries so full lineage resolution is preserved.
    """
    candidates = []
    for item in downloads:
        url = str(item.get("url", ""))
        alias = str(item.get("alias") or Path(url).name).lower()
        dtype = str(item.get("download_type", "")).lower()
        if "taxonomic" not in dtype or not url.endswith(".tsv"):
            continue
        if "phylum" in alias or "taxonomy_abundances" not in alias:
            continue
        # Prefer SSU or general taxonomy tables over LSU-only when multiple exist on the same version.
        prefer_ssu = 1 if ("ssu" in alias or "lsu" not in alias) else 0
        candidates.append((extract_pipeline_version(alias), prefer_ssu, item))

    if not candidates:
        return None
    candidates.sort(key=lambda entry: (entry[0], entry[1]), reverse=True)
    return candidates[0][2]


def fetch_study_taxonomy_tsv(
    client: httpx.Client, study_accession: str, cache_dir: Path
) -> tuple[str, Path] | None:
    """Locate, download (with local caching), and return (filename, local_path) for a study."""
    detail_resp = client.get(f"{MGNIFY_API_V2}/studies/{study_accession}")
    detail_resp.raise_for_status()
    download = select_taxonomy_download(detail_resp.json().get("downloads") or [])
    if download is None:
        return None

    url = str(download["url"])
    filename = Path(url).name
    cached_path = cache_dir / f"{study_accession}_{filename}"
    if not cached_path.exists():
        cache_dir.mkdir(parents=True, exist_ok=True)
        with client.stream("GET", url) as resp:
            resp.raise_for_status()
            with cached_path.open("wb") as handle:
                for chunk in resp.iter_bytes():
                    handle.write(chunk)
    return filename, cached_path


def iter_tidy_abundance_rows(
    matrix_path: Path,
    study_accession: str,
    experiment_types: str,
    pipeline_file: str,
) -> Iterator[dict[str, str]]:
    """Convert one wide MGnify taxonomy matrix (taxa x sample_runs) into tidy long rows.

    MGnify taxonomy matrices store exclusive read counts per node, so dividing each
    cell by its column sum yields sample-level relative abundances summing to 1.0.
    """
    with matrix_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if not header or len(header) < 2:
            return
        sample_runs = [col.strip() for col in header[1:]]

        # Two-pass streaming keeps memory tiny even on large studies with hundreds of runs.
        totals = [0.0] * len(sample_runs)
        for row in reader:
            if len(row) < 2:
                continue
            for idx, raw_val in enumerate(row[1 : len(sample_runs) + 1]):
                totals[idx] += float(raw_val or 0.0)

    with matrix_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        next(reader, None)  # skip header
        for row in reader:
            if len(row) < 2:
                continue
            taxonomy = row[0].strip()
            for idx, raw_val in enumerate(row[1 : len(sample_runs) + 1]):
                count = float(raw_val or 0.0)
                if count <= 0.0 or totals[idx] <= 0.0:
                    continue
                rel_abund = count / totals[idx]
                yield {
                    "study_accession": study_accession,
                    "sample_run": sample_runs[idx],
                    "experiment_types": experiment_types,
                    "pipeline_file": pipeline_file,
                    "taxonomy": taxonomy,
                    "read_count": f"{count:g}",
                    "relative_abundance": f"{rel_abund:.8f}",
                }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Fetch MGnify study taxonomy abundance TSVs and convert to tidy long format."
    )
    parser.add_argument("--studies-tsv", type=Path, required=True, help="Filtered studies TSV from mgnify.py.")
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path("data/cache/mgnify"),
        help="Local cache folder for raw downloaded study TSVs.",
    )
    parser.add_argument("--out", type=Path, required=True, help="Output tidy long-format TSV path.")
    parser.add_argument("--max-studies", type=int, default=10, help="Max studies with tables to process.")
    parser.add_argument("--timeout", type=float, default=30.0, help="HTTP timeout in seconds.")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    studies = read_studies_tsv(args.studies_tsv)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    studies_used = 0
    rows_written = 0

    with (
        httpx.Client(timeout=args.timeout, follow_redirects=True) as client,
        args.out.open("w", encoding="utf-8", newline="\n") as out_handle,
    ):
        writer = csv.DictWriter(out_handle, fieldnames=LONG_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()

        for study in studies:
            if studies_used >= args.max_studies:
                break
            acc = study["accession"]
            result = fetch_study_taxonomy_tsv(client, acc, args.cache_dir)
            if result is None:
                print(f"  [skip] {acc}: no study-level taxonomy_abundances TSV available")
                continue

            pipeline_file, local_path = result
            study_rows = 0
            for tidy_row in iter_tidy_abundance_rows(
                local_path, acc, study.get("experiment_types", ""), pipeline_file
            ):
                writer.writerow(tidy_row)
                study_rows += 1

            studies_used += 1
            rows_written += study_rows
            print(f"  [ok]   {acc}: {pipeline_file} -> {study_rows} non-zero taxon-sample rows")

    print(f"\nDone: {studies_used} studies -> {rows_written} tidy rows saved to {args.out}")


if __name__ == "__main__":
    main()
