"""Parse Kraken2, MMseqs2 (Kraken-style) and Bracken reports into a tidy TSV.

Supports:
  - Kraken2 `--report` files (6-column indented taxonomy tree)
  - MMseqs2 `easy-taxonomy` `*_report` files (same 6-column Kraken-style format)
  - Bracken `-o` abundance TSV files (headered 7-column format)

Run directly:
    python -m biomesmith.drafter.parse_reports \\
        --report sample1.kreport --sample-id ERR1101751 \\
        --molecule dna --rank S --out data/sample1_species.tsv
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

REPORT_FIELDS = (
    "sample_id",
    "molecule_type",
    "classifier",
    "kingdom",
    "rank",
    "taxid",
    "taxon_name",
    "clade_reads",
    "relative_abundance",
)

# Canonical NCBI TaxIDs for high-level kingdom/domain assignment while walking the report tree.
KINGDOM_TAXIDS: dict[int, str] = {
    2: "bacteria",
    2157: "archaea",
    10239: "viruses",
    4751: "fungi",
    2759: "eukaryota",
    0: "unclassified",
}


def infer_kingdom_from_stack(ancestors: list[tuple[int, int]]) -> str:
    """Resolve the most specific kingdom label from active (indent, taxid) ancestors.

    Checks deepest ancestor first so Fungi (4751) overrides broader Eukaryota (2759).
    """
    for _, taxid in reversed(ancestors):
        if taxid in KINGDOM_TAXIDS:
            return KINGDOM_TAXIDS[taxid]
    return "other"


def is_bracken_table(first_line: str) -> bool:
    """Detect Bracken '-o' TSV output by its standard header columns."""
    cols = [c.strip().lower() for c in first_line.split("\t")]
    return len(cols) >= 7 and cols[0] == "name" and cols[1] == "taxonomy_id"


def parse_kraken_style_report(
    report_path: Path,
    sample_id: str,
    molecule_type: str,
    target_rank: str = "S",
    classifier: str = "kraken2_or_mmseqs2",
    min_reads: int = 1,
) -> list[dict[str, str]]:
    """Stream a 6-column Kraken2/MMseqs2 report and extract rows at target_rank.

    Relative abundances are normalised across extracted target_rank taxa plus
    unclassified reads (if target_rank='S'/'G') using total classified+unclassified reads.
    """
    ancestors: list[tuple[int, int]] = []
    extracted: list[tuple[str, str, int, str, int]] = []
    total_reads = 0

    with report_path.open("r", encoding="utf-8") as handle:
        for line_num, raw_line in enumerate(handle, start=1):
            if not raw_line.strip():
                continue
            parts = raw_line.rstrip("\r\n").split("\t")
            if len(parts) < 6:
                raise ValueError(
                    f"{report_path}:{line_num} expected 6 tab-separated columns, got {len(parts)}."
                )

            clade_reads = int(parts[1].strip())
            rank_code = parts[3].strip()
            taxid = int(parts[4].strip())
            raw_name = parts[5]
            indent = len(raw_name) - len(raw_name.lstrip(" "))
            taxon_name = raw_name.strip()

            # Root (R) + Unclassified (U) together equal total input reads in Kraken/MMseqs2 reports.
            if rank_code in ("R", "U"):
                total_reads += clade_reads

            while ancestors and ancestors[-1][0] >= indent:
                ancestors.pop()
            ancestors.append((indent, taxid))

            if rank_code == target_rank and clade_reads >= min_reads:
                kingdom = infer_kingdom_from_stack(ancestors)
                extracted.append((kingdom, rank_code, taxid, taxon_name, clade_reads))

    denom = total_reads if total_reads > 0 else sum(r[4] for r in extracted)
    if denom <= 0:
        return []

    return [
        {
            "sample_id": sample_id,
            "molecule_type": molecule_type,
            "classifier": classifier,
            "kingdom": kingdom,
            "rank": rank_code,
            "taxid": str(taxid),
            "taxon_name": taxon_name,
            "clade_reads": str(clade_reads),
            "relative_abundance": f"{clade_reads / denom:.8f}",
        }
        for kingdom, rank_code, taxid, taxon_name, clade_reads in extracted
    ]


def parse_bracken_table(
    report_path: Path,
    sample_id: str,
    molecule_type: str,
    min_reads: int = 1,
) -> list[dict[str, str]]:
    """Parse a headered Bracken '-o' abundance TSV into the canonical tidy schema."""
    rows: list[dict[str, str]] = []
    with report_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for record in reader:
            est_reads = int(record["new_est_reads"])
            if est_reads < min_reads:
                continue
            rows.append(
                {
                    "sample_id": sample_id,
                    "molecule_type": molecule_type,
                    "classifier": "bracken",
                    "kingdom": "unassigned",  # Bracken TSV lacks lineage; enrich via NCBI taxdump if needed.
                    "rank": record["taxonomy_lvl"].strip(),
                    "taxid": record["taxonomy_id"].strip(),
                    "taxon_name": record["name"].strip(),
                    "clade_reads": str(est_reads),
                    "relative_abundance": f"{float(record['fraction_total_reads']):.8f}",
                }
            )
    return rows


def parse_report(
    report_path: Path,
    sample_id: str,
    molecule_type: str,
    target_rank: str = "S",
    min_reads: int = 1,
) -> list[dict[str, str]]:
    """Auto-detect report format (Kraken2/MMseqs2 vs. Bracken TSV) and parse it."""
    if molecule_type not in ("dna", "rna"):
        raise ValueError(f"molecule_type must be 'dna' or 'rna' (got '{molecule_type}').")
    with report_path.open("r", encoding="utf-8") as handle:
        first_line = next((line for line in handle if line.strip()), "")
    if not first_line:
        return []
    if is_bracken_table(first_line):
        return parse_bracken_table(report_path, sample_id, molecule_type, min_reads=min_reads)
    return parse_kraken_style_report(
        report_path, sample_id, molecule_type, target_rank=target_rank, min_reads=min_reads
    )


def write_tidy_report(rows: list[dict[str, str]], output_path: Path) -> None:
    """Write parsed taxonomy records to a UTF-8 LF TSV."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="\n") as handle:
        writer = csv.DictWriter(handle, fieldnames=REPORT_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Parse Kraken2, MMseqs2, or Bracken taxonomy reports into tidy TSV."
    )
    parser.add_argument("--report", type=Path, required=True, help="Input Kraken2/MMseqs2/Bracken report.")
    parser.add_argument("--sample-id", required=True, help="Sample or run accession (such as ERR1101751).")
    parser.add_argument("--molecule", required=True, choices=("dna", "rna"), help="Nucleic acid type.")
    parser.add_argument("--rank", default="S", help="Target rank for Kraken/MMseqs2 reports (default: S).")
    parser.add_argument("--min-reads", type=int, default=1, help="Minimum clade reads to retain a taxon.")
    parser.add_argument("--out", type=Path, required=True, help="Output tidy TSV path.")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    rows = parse_report(
        args.report,
        sample_id=args.sample_id,
        molecule_type=args.molecule,
        target_rank=args.rank,
        min_reads=args.min_reads,
    )
    write_tidy_report(rows, args.out)

    by_kingdom: dict[str, float] = {}
    for row in rows:
        by_kingdom[row["kingdom"]] = by_kingdom.get(row["kingdom"], 0.0) + float(row["relative_abundance"])

    print(f"Parsed {len(rows)} taxa ({args.molecule.upper()}, rank={args.rank}) -> {args.out}")
    for kingdom, frac in sorted(by_kingdom.items(), key=lambda kv: kv[1], reverse=True):
        print(f"  {kingdom:12s}: {frac:.2%}")


if __name__ == "__main__":
    main()
