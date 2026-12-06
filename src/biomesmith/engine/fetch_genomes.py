"""Resolve and fetch reference genomes for a BiomeRecipe and write recipe.lock.json.

Resolution strategy:
  - Explicit accession(s) (such as NC_039477.1) -> NCBI E-utilities efetch (nuccore) or Datasets (GCF_/GCA_)
  - Cellular taxa (bacteria, archaea, fungi, eukaryote) -> NCBI Datasets v2 /genome/taxon/{taxid}
  - Viruses -> NCBI RefSeq complete genomes first, falling back to NCBI Datasets v2 /virus/taxon/{taxid}
  - Optional `--local-override taxid=/path/to/genome.fa` reuses existing cluster references (such as GRCh38)

Run directly:
    python -m biomesmith.engine.fetch_genomes \\
        --recipe recipes/examples/wastewater_influent.yaml \\
        --genomes-dir genomes --lock-out data/wastewater.lock.json --resolve-only
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
import time
import zipfile
from pathlib import Path

import httpx

from biomesmith.schema import BiomeRecipe, TaxonEntry, load_recipe

DATASETS_V2 = "https://api.ncbi.nlm.nih.gov/datasets/v2"
EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"


def ncbi_headers() -> dict[str, str]:
    """Build optional NCBI API headers from environment (never hard-code API keys)."""
    api_key = os.environ.get("NCBI_API_KEY", "").strip()
    return {"api-key": api_key} if api_key else {}


def _get_with_retry(
    client: httpx.Client,
    url: str,
    *,
    params: dict | None = None,
    headers: dict[str, str] | None = None,
    max_retries: int = 5,
    base_backoff: float = 1.0,
) -> httpx.Response:
    """Issue a GET request with exponential retry backoff on HTTP 429/5xx throttling."""
    for attempt in range(max_retries + 1):
        resp = client.get(url, params=params, headers=headers)
        if resp.status_code not in {429, 500, 502, 503, 504} or attempt == max_retries:
            return resp
        retry_after = resp.headers.get("Retry-After", "").strip()
        try:
            delay = float(retry_after) if retry_after else base_backoff * (2**attempt)
        except ValueError:
            delay = base_backoff * (2**attempt)
        time.sleep(max(delay, 0.0))
    raise RuntimeError("Unreachable retry loop exit.")


def resolve_cellular_assembly(client: httpx.Client, taxid: int) -> dict:
    """Resolve the best RefSeq reference (or representative/GenBank) assembly for a cellular TaxID."""
    url = f"{DATASETS_V2}/genome/taxon/{taxid}/dataset_report"
    # Try reference RefSeq first, then any RefSeq, then any GenBank assembly.
    filter_tiers = (
        {"filters.reference_only": "true", "page_size": 1},
        {"filters.assembly_source": "refseq", "page_size": 1},
        {"page_size": 1},
    )
    for params in filter_tiers:
        resp = _get_with_retry(client, url, params=params, headers=ncbi_headers())
        resp.raise_for_status()
        reports = resp.json().get("reports") or []
        if reports:
            top = reports[0]
            stats = top.get("assembly_stats") or {}
            return {
                "accession": top["accession"],
                "source": "ncbi_datasets_genome",
                "estimated_length_bp": int(stats.get("total_sequence_length") or 0),
            }
    raise LookupError(f"No NCBI genome assembly found for TaxID {taxid}.")


def resolve_viral_accession(client: httpx.Client, taxid: int) -> dict:
    """Resolve a complete RefSeq (NC_*) viral genome first, falling back to NCBI Virus GenBank."""
    # Prefer canonical NCBI RefSeq complete genomes so we don't pick short GenBank VP1/amplicon fragments.
    for term in (
        f"txid{taxid}[Organism:exp] AND refseq[filter] AND complete genome[title]",
        f"txid{taxid}[Organism:exp] AND refseq[filter]",
    ):
        esearch_params: dict[str, str | int] = {
            "db": "nuccore",
            "term": term,
            "retmode": "json",
            "idtype": "acc",
            "retmax": 1,
        }
        if api_key := os.environ.get("NCBI_API_KEY", "").strip():
            esearch_params["api_key"] = api_key
        er = _get_with_retry(client, ESEARCH_URL, params=esearch_params)
        er.raise_for_status()
        id_list = er.json().get("esearchresult", {}).get("idlist") or []
        if id_list:
            return {"accession": id_list[0], "source": "ncbi_nuccore_refseq", "estimated_length_bp": 0}

    url = f"{DATASETS_V2}/virus/taxon/{taxid}/dataset_report"
    resp = _get_with_retry(client, url, params={"page_size": 25}, headers=ncbi_headers())
    if resp.status_code == 200:
        reports = resp.json().get("reports") or []
        if reports:
            reports.sort(
                key=lambda r: (
                    str(r.get("accession", "")).startswith("NC_"),
                    str(r.get("completeness", "")).upper() == "COMPLETE",
                    int(r.get("length") or 0),
                ),
                reverse=True,
            )
            top = reports[0]
            return {
                "accession": top["accession"],
                "source": "ncbi_datasets_virus",
                "estimated_length_bp": int(top.get("length") or 0),
            }

    raise LookupError(f"No viral RefSeq/GenBank genome found for TaxID {taxid}.")


def resolve_taxon(client: httpx.Client, taxon: TaxonEntry) -> dict:
    """Determine the exact accession and download source for one recipe taxon."""
    if taxon.accessions:
        acc = taxon.accessions[0].strip()
        source = "ncbi_datasets_genome" if acc.startswith(("GCF_", "GCA_")) else "ncbi_nuccore_efetch"
        return {"accession": acc, "source": source, "estimated_length_bp": 0}
    if taxon.kingdom == "viruses":
        return resolve_viral_accession(client, taxon.taxid)
    return resolve_cellular_assembly(client, taxon.taxid)


def compute_fasta_stats(fasta_path: Path) -> dict[str, int | float | str]:
    """Stream a FASTA file to compute exact length, contig count, GC fraction, and SHA-256."""
    length_bp = 0
    gc_count = 0
    contigs = 0
    digest = hashlib.sha256()

    with fasta_path.open("rb") as handle:
        for raw_line in handle:
            digest.update(raw_line)
            if raw_line.startswith(b">"):
                contigs += 1
                continue
            seq = raw_line.strip().upper()
            length_bp += len(seq)
            gc_count += seq.count(b"G") + seq.count(b"C")

    if length_bp == 0:
        raise ValueError(f"FASTA file {fasta_path} contains 0 sequence bases.")
    return {
        "genome_length_bp": length_bp,
        "contig_count": contigs,
        "gc_fraction": round(gc_count / length_bp, 4),
        "sha256": digest.hexdigest(),
    }


def download_genome_fasta(
    client: httpx.Client, accession: str, source: str, genomes_dir: Path
) -> Path:
    """Download and cache a reference FASTA for an assembly or nucleotide accession."""
    genomes_dir.mkdir(parents=True, exist_ok=True)
    target_path = genomes_dir / f"{accession}.fna"
    if target_path.exists() and target_path.stat().st_size > 0:
        return target_path

    if source == "ncbi_datasets_genome":
        url = f"{DATASETS_V2}/genome/accession/{accession}/download"
        resp = _get_with_retry(
            client,
            url,
            params={"include_annotation_type": "GENOME_FASTA"},
            headers=ncbi_headers(),
        )
        resp.raise_for_status()
        with zipfile.ZipFile(io.BytesIO(resp.content)) as archive:
            fna_members = [n for n in archive.namelist() if n.endswith(".fna")]
            if not fna_members:
                raise ValueError(f"No .fna FASTA found inside NCBI Datasets zip for {accession}.")
            with archive.open(fna_members[0]) as src, target_path.open("wb") as dst:
                while chunk := src.read(1 << 20):
                    dst.write(chunk)
        return target_path

    # Viral / nuccore accessions fetch directly as plain FASTA via E-utilities.
    params = {"db": "nuccore", "id": accession, "rettype": "fasta", "retmode": "text"}
    if api_key := os.environ.get("NCBI_API_KEY", "").strip():
        params["api_key"] = api_key
    with client.stream("GET", EFETCH_URL, params=params) as resp:
        resp.raise_for_status()
        with target_path.open("wb") as dst:
            for chunk in resp.iter_bytes():
                dst.write(chunk)
    return target_path


def parse_local_overrides(raw_overrides: list[str]) -> dict[int, Path]:
    """Parse repeatable '--local-override TAXID=/path/to/genome.fa' mappings."""
    overrides: dict[int, Path] = {}
    for item in raw_overrides:
        if "=" not in item:
            raise ValueError(f"Invalid --local-override '{item}'. Expected 'TAXID=/path/to/file.fa'.")
        taxid_str, path_str = item.split("=", 1)
        overrides[int(taxid_str.strip())] = Path(path_str.strip())
    return overrides


def build_lockfile(
    recipe: BiomeRecipe,
    genomes_dir: Path,
    resolve_only: bool = False,
    max_genome_mb: float | None = None,
    local_overrides: dict[int, Path] | None = None,
    client: httpx.Client | None = None,
    request_delay: float | None = None,
) -> dict:
    """Resolve (and optionally download) all recipe taxa into a reproducible lock dictionary."""
    overrides = local_overrides or {}
    own_client = client is None
    has_key = bool(os.environ.get("NCBI_API_KEY", "").strip())
    delay = (0.12 if has_key else 0.35) if request_delay is None else request_delay
    http_client = client or httpx.Client(timeout=120.0, follow_redirects=True)
    entries: list[dict] = []

    try:
        for idx, taxon in enumerate(recipe.taxa):
            if taxon.taxid in overrides:
                local_path = overrides[taxon.taxid]
                stats = compute_fasta_stats(local_path)
                entries.append(
                    {
                        "name": taxon.name,
                        "taxid": taxon.taxid,
                        "kingdom": taxon.kingdom,
                        "relative_abundance": taxon.relative_abundance,
                        "accession": local_path.stem,
                        "source": "local_override",
                        "status": "ready",
                        "fasta_path": str(local_path),
                        **stats,
                    }
                )
                continue

            if idx > 0 and delay > 0:
                time.sleep(delay)
            resolved = resolve_taxon(http_client, taxon)
            est_mb = resolved["estimated_length_bp"] / 1_000_000.0
            skip_size = max_genome_mb is not None and est_mb > max_genome_mb

            record = {
                "name": taxon.name,
                "taxid": taxon.taxid,
                "kingdom": taxon.kingdom,
                "relative_abundance": taxon.relative_abundance,
                "accession": resolved["accession"],
                "source": resolved["source"],
                "estimated_length_bp": resolved["estimated_length_bp"],
                "status": "resolved_only" if (resolve_only or skip_size) else "ready",
                "fasta_path": None,
            }

            if not resolve_only and not skip_size:
                fasta_path = download_genome_fasta(
                    http_client, resolved["accession"], resolved["source"], genomes_dir
                )
                record["fasta_path"] = str(fasta_path)
                record.update(compute_fasta_stats(fasta_path))
            elif skip_size:
                record["status"] = f"skipped_gt_{max_genome_mb:g}mb"

            entries.append(record)
    finally:
        if own_client:
            http_client.close()

    return {
        "schema_version": recipe.schema_version,
        "recipe_name": recipe.metadata.name,
        "biome": recipe.biome.label,
        "taxa": entries,
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Resolve & fetch NCBI reference genomes for a recipe.")
    parser.add_argument("--recipe", type=Path, required=True, help="Input BiomeRecipe YAML.")
    parser.add_argument("--genomes-dir", type=Path, default=Path("genomes"), help="Local FASTA cache dir.")
    parser.add_argument("--lock-out", type=Path, required=True, help="Output recipe.lock.json path.")
    parser.add_argument("--resolve-only", action="store_true", help="Resolve accessions without downloading.")
    parser.add_argument(
        "--max-genome-mb",
        type=float,
        default=None,
        help="Optional size cap (Mb) to skip downloading huge eukaryotic host genomes locally.",
    )
    parser.add_argument(
        "--local-override",
        action="append",
        default=[],
        help="Reuse an existing local FASTA: 'TAXID=/path/to/genome.fa' (repeatable).",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    recipe = load_recipe(args.recipe)
    overrides = parse_local_overrides(args.local_override)

    lock = build_lockfile(
        recipe,
        genomes_dir=args.genomes_dir,
        resolve_only=args.resolve_only,
        max_genome_mb=args.max_genome_mb,
        local_overrides=overrides,
    )
    args.lock_out.parent.mkdir(parents=True, exist_ok=True)
    args.lock_out.write_text(json.dumps(lock, indent=2) + "\n", encoding="utf-8")

    print(f"Lockfile written -> {args.lock_out} ({len(lock['taxa'])} taxa)")
    for item in lock["taxa"]:
        length_bp = item.get("genome_length_bp") or item.get("estimated_length_bp") or 0
        print(
            f"  {item['taxid']:<8}  {item['accession']:<16}  {length_bp:>12,} bp  "
            f"[{item['status']}]  {item['name']}"
        )


if __name__ == "__main__":
    main()
