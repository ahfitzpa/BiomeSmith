"""Pool multiple parsed Kraken2/MMseqs2 reports into a consensus BiomeRecipe YAML.

Combines N independent runs (such as 10 runs x 250k stratified reads = 2.5M pooled reads):
  - Core community: ranked by cross-run median relative abundance (with Q25-Q75 range).
  - Optional rare tail: preserves low-abundance taxa detected in >=1 run using a power-law tail.
  - Optional spike-ins: injects trace targets (such as Norovirus GII at 1e-4) and rescales background.

Run directly:
    python -m biomesmith.drafter.aggregate_reports \\
        --reports data/reports/*.tsv --biome wastewater --molecule rna \\
        --top-n 30 --rare-tail-taxa 20 --rare-tail-fraction 0.05 \\
        --spike-in "Norovirus GII:122929:viruses:ssRNA+:0.0001" \\
        --out recipes/drafts/wastewater_rna_consensus.yaml
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from statistics import median

import yaml

from biomesmith.drafter.presets import BIOME_PRESETS
from biomesmith.schema import BiomeRecipe

KINGDOM_MAP = {
    "bacteria": "bacteria",
    "archaea": "archaea",
    "viruses": "viruses",
    "fungi": "fungi",
    "eukaryota": "host_or_eukaryote",
    "host_or_eukaryote": "host_or_eukaryote",
}
DEFAULT_NUCLEIC_ACID = {"dna": "dsDNA", "rna": "ssRNA+"}


def quantile(sorted_values: list[float], q: float) -> float:
    """Linear-interpolated quantile on a pre-sorted non-empty list."""
    idx = (len(sorted_values) - 1) * q
    lo = int(idx)
    hi = min(lo + 1, len(sorted_values) - 1)
    frac = idx - lo
    return sorted_values[lo] * (1.0 - frac) + sorted_values[hi] * frac


def load_tidy_reports(report_paths: list[Path]) -> tuple[list[str], dict[int, dict]]:
    """Aggregate per-sample relative abundances by NCBI TaxID across multiple report TSVs."""
    sample_ids: list[str] = []
    taxa_stats: dict[int, dict] = {}

    for path in report_paths:
        with path.open("r", encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                kingdom = KINGDOM_MAP.get(row.get("kingdom", "").lower())
                if kingdom is None:
                    continue  # Drop unclassified / root / unassigned rows from recipe taxa.
                sample_id = row["sample_id"].strip()
                if sample_id not in sample_ids:
                    sample_ids.append(sample_id)

                taxid = int(row["taxid"])
                entry = taxa_stats.setdefault(
                    taxid,
                    {
                        "taxid": taxid,
                        "name": row["taxon_name"].strip(),
                        "rank": row.get("rank", "S").strip(),
                        "kingdom": kingdom,
                        "classifier": row.get("classifier", "kraken2_or_mmseqs2"),
                        "by_sample": {},
                    },
                )
                entry["by_sample"][sample_id] = float(row["relative_abundance"])

    return sample_ids, taxa_stats


def parse_spike_in(spec: str) -> dict:
    """Parse 'name:taxid:kingdom:nucleic_acid:abundance' into a TaxonEntry dict."""
    parts = [p.strip() for p in spec.split(":")]
    if len(parts) != 5:
        raise ValueError(
            f"Invalid --spike-in '{spec}'. Expected 'name:taxid:kingdom:nucleic_acid:abundance'."
        )
    name, taxid_str, kingdom, nucleic_acid, abund_str = parts
    abundance = float(abund_str)
    if not (0.0 < abundance < 1.0):
        raise ValueError(f"Spike-in abundance must be in (0, 1), got {abundance}.")
    return {
        "name": name,
        "taxid": int(taxid_str),
        "rank": "species",
        "kingdom": KINGDOM_MAP.get(kingdom.lower(), kingdom.lower()),
        "nucleic_acid": nucleic_acid,
        "relative_abundance": abundance,
        "role": "spike_in",
        "genome_policy": "reference_or_representative",
        "evidence": [{"source_id": "user_spike_in", "assay_type": "other", "note": "Explicit target spike-in."}],
    }


def build_consensus_recipe(
    report_paths: list[Path],
    biome_key: str,
    molecule_type: str,
    top_n: int = 0,
    min_prevalence: float = 0.2,
    rare_tail_taxa: int = 0,
    rare_tail_fraction: float = 0.05,
    spike_ins: list[dict] | None = None,
    estimator: str = "mean",
    exclude_taxids: set[int] | None = None,
) -> BiomeRecipe:
    """Summarise multi-run reports into a validated BiomeRecipe with optional rare tail and spike-ins.

    Set top_n=0 (the default) to keep every taxon passing min_prevalence without capping.
    Uses a single consistent cross-run estimator ('mean' pooled fraction or 'median').
    """
    if molecule_type not in ("dna", "rna"):
        raise ValueError(f"molecule_type must be 'dna' or 'rna' (got '{molecule_type}').")
    if estimator not in ("mean", "median"):
        raise ValueError(f"estimator must be 'mean' or 'median' (got '{estimator}').")
    sample_ids, taxa_stats = load_tidy_reports(report_paths)
    if not sample_ids or not taxa_stats:
        raise ValueError("No classified taxa found across the provided reports.")

    n_samples = len(sample_ids)
    assay_type = "shotgun_dna" if molecule_type == "dna" else "metatranscriptome_rna"
    spike_list = list(spike_ins or [])
    excluded = set(exclude_taxids or ()) | {s["taxid"] for s in spike_list}
    spike_total = sum(s["relative_abundance"] for s in spike_list)
    if spike_total >= 1.0:
        raise ValueError(f"Total spike-in abundance ({spike_total}) must be < 1.0.")

    # Compute cross-run summary stats (zero-padded for samples where a taxon was absent).
    ranked: list[dict] = []
    for entry in taxa_stats.values():
        if entry["taxid"] in excluded:
            continue
        vals = sorted(entry["by_sample"].get(sid, 0.0) for sid in sample_ids)
        prevalence = sum(1 for v in vals if v > 0.0) / n_samples
        med = median(vals)
        avg = sum(vals) / n_samples
        score = avg if estimator == "mean" else med
        ranked.append(
            {
                **entry,
                "median": med,
                "mean": avg,
                "score": score,
                "q25": quantile(vals, 0.25),
                "q75": quantile(vals, 0.75),
                "prevalence": prevalence,
            }
        )

    ranked.sort(key=lambda r: (r["score"], r["mean"]), reverse=True)
    qualifying = [r for r in ranked if r["prevalence"] >= min_prevalence and r["score"] > 0.0]
    core = qualifying[:top_n] if top_n > 0 else qualifying
    if not core:
        core = [r for r in ranked if r["mean"] > 0.0][: top_n or None]

    core_taxids = {r["taxid"] for r in core}
    tail_candidates = [r for r in ranked if r["taxid"] not in core_taxids][:rare_tail_taxa]

    # Allocate probability mass cleanly: spike_total + tail_total + core_total == 1.0.
    available = 1.0 - spike_total
    core_raw_weights = [r["score"] if r["score"] > 0 else r["mean"] for r in core]
    core_raw_sum = sum(core_raw_weights)
    tail_total = min(rare_tail_fraction, available * 0.5) if tail_candidates else 0.0

    # Cap optional rare-tail mass so the #1 tail taxon never exceeds the smallest core taxon.
    if tail_candidates and tail_total > 0.0 and core_raw_sum > 0.0:
        zipf_weights = [1.0 / ((i + 1) ** 1.2) for i in range(len(tail_candidates))]
        zipf_sum = sum(zipf_weights)
        min_core_share = min(core_raw_weights) / core_raw_sum
        top_tail_share = zipf_weights[0] / zipf_sum
        if top_tail_share > 0.0:
            # Solve tail_total * top_tail_share <= (available - tail_total) * min_core_share.
            max_monotonic_tail = available * min_core_share / (top_tail_share + min_core_share)
            tail_total = min(tail_total, max_monotonic_tail)

    core_total = available - tail_total
    taxa_entries: list[dict] = []

    for r, raw_w in zip(core, core_raw_weights):
        rel = round((raw_w / core_raw_sum) * core_total, 10)
        if rel <= 0.0:
            continue
        taxa_entries.append(
            {
                "name": r["name"],
                "taxid": r["taxid"],
                "rank": "species" if r["rank"] == "S" else r["rank"],
                "kingdom": r["kingdom"],
                "nucleic_acid": DEFAULT_NUCLEIC_ACID[molecule_type],
                "relative_abundance": rel,
                "abundance_range": [round(r["q25"], 6), round(r["q75"], 6)],
                "role": "baseline",
                "genome_policy": "reference_or_representative",
                "evidence": [
                    {
                        "source_id": f"pooled_{r['classifier']}_{n_samples}runs",
                        "assay_type": assay_type,
                        "note": f"Prevalence {r['prevalence']:.0%} across {n_samples} runs.",
                    }
                ],
            }
        )

    if tail_candidates and tail_total > 0.0:
        # Zipfian / power-law weights (1 / rank^1.2) mimic natural environmental long-tail distributions.
        zipf_weights = [1.0 / ((i + 1) ** 1.2) for i in range(len(tail_candidates))]
        zipf_sum = sum(zipf_weights)
        for r, w in zip(tail_candidates, zipf_weights):
            rel = round((w / zipf_sum) * tail_total, 10)
            if rel <= 0.0:
                continue
            taxa_entries.append(
                {
                    "name": r["name"],
                    "taxid": r["taxid"],
                    "rank": "species" if r["rank"] == "S" else r["rank"],
                    "kingdom": r["kingdom"],
                    "nucleic_acid": DEFAULT_NUCLEIC_ACID[molecule_type],
                    "relative_abundance": rel,
                    "role": "baseline",
                    "genome_policy": "reference_or_representative",
                    "evidence": [
                        {
                            "source_id": f"rare_tail_{n_samples}runs",
                            "assay_type": assay_type,
                            "note": f"Rare-tail member (prevalence {r['prevalence']:.0%}, power-law weighted).",
                        }
                    ],
                }
            )

    taxa_entries.sort(key=lambda t: t["relative_abundance"], reverse=True)
    taxa_entries.extend(spike_list)

    # Absorb any tiny floating-point rounding drift into the most abundant baseline taxon.
    drift = 1.0 - sum(t["relative_abundance"] for t in taxa_entries)
    taxa_entries[0]["relative_abundance"] = round(taxa_entries[0]["relative_abundance"] + drift, 10)

    kingdom_fractions: dict[str, float] = {}
    for t in taxa_entries:
        kingdom_fractions[t["kingdom"]] = round(
            kingdom_fractions.get(t["kingdom"], 0.0) + t["relative_abundance"], 10
        )

    preset = BIOME_PRESETS.get(biome_key.lower())
    recipe_dict = {
        "schema_version": "0.1",
        "metadata": {
            "name": f"{biome_key}_{molecule_type}_consensus_{n_samples}runs",
            "description": (
                f"Empirical {molecule_type.upper()} consensus biome pooled across {n_samples} runs "
                f"({len(core)} core, {len(tail_candidates)} rare-tail, {len(spike_list)} spike-ins)."
            ),
            "created_by": "biomesmith.drafter.aggregate_reports",
            "draft_mode": "empirical_mgnify",
        },
        "biome": {
            "label": preset.label if preset else biome_key,
            "envo_id": preset.envo_id if preset else None,
            "mgnify_lineage": preset.mgnify_lineage if preset else None,
            "sample_matrix": f"{molecule_type}_pooled_empirical",
        },
        "kingdom_fractions": kingdom_fractions,
        "taxa": taxa_entries,
        "library_prep": {"molecule_target": "dna" if molecule_type == "dna" else "rna_cDNA"},
    }
    return BiomeRecipe.model_validate(recipe_dict)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Aggregate parsed reports into a BiomeRecipe YAML.")
    parser.add_argument("--reports", type=Path, nargs="+", required=True, help="Parsed report TSVs from parse_reports.py.")
    parser.add_argument("--biome", required=True, help="Biome preset key or label (such as wastewater).")
    parser.add_argument("--molecule", required=True, choices=("dna", "rna"), help="Nucleic acid type.")
    parser.add_argument(
        "--top-n",
        type=int,
        default=0,
        help="Optional cap on core taxa to retain (0 = uncapped, retain all qualifying taxa).",
    )
    parser.add_argument("--min-prevalence", type=float, default=0.2, help="Min fraction of runs for core taxa.")
    parser.add_argument("--rare-tail-taxa", type=int, default=0, help="Optional number of rare-tail taxa.")
    parser.add_argument("--rare-tail-fraction", type=float, default=0.05, help="Total fraction for rare tail.")
    parser.add_argument(
        "--estimator",
        choices=("mean", "median"),
        default="mean",
        help="Consistent cross-run abundance estimator ('mean' pooled fraction or 'median').",
    )
    parser.add_argument(
        "--exclude-taxid",
        type=int,
        action="append",
        default=[],
        help="Optional NCBI TaxID to exclude (repeatable, such as 9606 for non-human RNA cross-hits).",
    )
    parser.add_argument(
        "--spike-in",
        action="append",
        default=[],
        help="Repeatable 'name:taxid:kingdom:nucleic_acid:abundance' (such as 'Norovirus GII:122929:viruses:ssRNA+:0.0001').",
    )
    parser.add_argument("--out", type=Path, required=True, help="Output BiomeRecipe YAML path.")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    spike_ins = [parse_spike_in(s) for s in args.spike_in]
    recipe = build_consensus_recipe(
        args.reports,
        biome_key=args.biome,
        molecule_type=args.molecule,
        top_n=args.top_n,
        min_prevalence=args.min_prevalence,
        rare_tail_taxa=args.rare_tail_taxa,
        rare_tail_fraction=args.rare_tail_fraction,
        spike_ins=spike_ins,
        estimator=args.estimator,
        exclude_taxids=set(args.exclude_taxid),
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(
        yaml.safe_dump(recipe.model_dump(exclude_none=True), sort_keys=False),
        encoding="utf-8",
    )
    print(f"Wrote validated consensus recipe ({len(recipe.taxa)} taxa) -> {args.out}")
    print("Kingdoms: " + ", ".join(f"{k}={v:.2%}" for k, v in recipe.kingdom_fractions.items()))


if __name__ == "__main__":
    main()
