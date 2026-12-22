"""Compile a BiomeRecipe and recipe.lock.json into a ground-truth manifest and simulator scripts.

Uses read-fraction abundance mode (matching Kraken2/MMseqs2 profiles), applies
molecule filtering and host depletion, and emits ready-to-run Linux/HPC scripts
for InSilicoSeq (Illumina) and Badread (ONT).

Run directly:
    python -m biomesmith.engine.plan_simulation \\
        --recipe recipes/examples/wastewater_influent.yaml \\
        --lock data/wastewater_influent.lock.json \\
        --backend insilicoseq --out-dir data/sim_wastewater
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from biomesmith.engine.icarust import render_icarust_script, render_icarust_toml
from biomesmith.schema import BiomeRecipe, load_recipe

PLAN_FIELDS = (
    "taxid",
    "name",
    "kingdom",
    "role",
    "accession",
    "fasta_path",
    "genome_length_bp",
    "raw_abundance",
    "effective_read_frac",
    "target_reads",
    "target_bases",
    "expected_depth_x",
)

# Typical single-end read length (or paired-end 2x150) used to estimate expected bases/depth for Illumina.
ILLUMINA_BASES_PER_READ = 150


def compute_contig_lengths(fasta_path: Path) -> list[tuple[str, int]]:
    """Stream a FASTA file and return (contig_id, length_bp) pairs in constant RAM."""
    contigs: list[tuple[str, int]] = []
    current_id: str | None = None
    current_len = 0

    with fasta_path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    contigs.append((current_id, current_len))
                current_id = line[1:].split()[0]
                current_len = 0
            else:
                current_len += len(line)
    if current_id is not None:
        contigs.append((current_id, current_len))
    return contigs


def compute_simulation_plan(recipe: BiomeRecipe, lock: dict, backend: str) -> list[dict]:
    """Apply wet-lab molecule/host-depletion filters and compute per-taxon read & base budgets."""
    if backend not in ("insilicoseq", "badread", "icarust"):
        raise ValueError(
            f"Unsupported backend '{backend}'. Choose 'insilicoseq', 'badread' or 'icarust'."
        )

    lock_by_taxid = {int(item["taxid"]): item for item in lock.get("taxa", [])}
    depletion = recipe.library_prep.host_depletion_efficiency
    molecule_target = recipe.library_prep.molecule_target
    mean_len = recipe.library_prep.fragmentation.mean_bp
    total_reads = recipe.simulation.total_reads

    # Compute surviving pre-normalisation weights after molecule filtering, host depletion and skipped genomes.
    weighted: list[tuple] = []
    for taxon in recipe.taxa:
        locked = lock_by_taxid.get(taxon.taxid)
        if locked is None:
            raise KeyError(f"TaxID {taxon.taxid} ({taxon.name}) missing from lockfile.")

        status = str(locked.get("status") or "")
        weight = taxon.relative_abundance
        if status.startswith("skipped_"):
            weight = 0.0
        elif molecule_target == "dna" and "RNA" in taxon.nucleic_acid:
            weight = 0.0
        elif taxon.role == "host_background":
            weight *= 1.0 - depletion
        weighted.append((taxon, locked, weight))

    weight_sum = sum(w for _, _, w in weighted)
    if weight_sum <= 0.0:
        raise ValueError("All taxa have 0 effective weight after molecule/host-depletion filtering.")

    # Convert normalised read fractions into integer read counts, bases and depth.
    rows: list[dict] = []
    for taxon, locked, weight in weighted:
        eff_frac = weight / weight_sum
        target_reads_i = round(total_reads * eff_frac)
        genome_bp = int(locked.get("genome_length_bp") or locked.get("estimated_length_bp") or 0)

        if backend in ("badread", "icarust"):
            # A long-read simulator cannot generate reads longer than the template genome itself.
            eff_read_len = min(mean_len, genome_bp) if genome_bp > 0 else mean_len
        else:
            eff_read_len = ILLUMINA_BASES_PER_READ

        target_bases_i = target_reads_i * eff_read_len
        depth_x = (target_bases_i / genome_bp) if genome_bp > 0 else 0.0

        rows.append(
            {
                "taxid": taxon.taxid,
                "name": taxon.name,
                "kingdom": taxon.kingdom,
                "role": taxon.role,
                "accession": locked["accession"],
                "fasta_path": locked.get("fasta_path") or f"genomes/{locked['accession']}.fna",
                "genome_length_bp": genome_bp,
                "raw_abundance": round(taxon.relative_abundance, 8),
                "effective_read_frac": round(eff_frac, 8),
                "target_reads": target_reads_i,
                "target_bases": target_bases_i,
                "expected_depth_x": round(depth_x, 4),
            }
        )
    return rows


def build_insilicoseq_abundance(plan_rows: list[dict]) -> list[tuple[str, float]]:
    """Split each taxon's effective_read_frac across its FASTA contigs proportionally to length.

    Falls back to accession-level entries when local FASTA files are not yet downloaded
    (such as dry-run planning from a `--resolve-only` lockfile).
    """
    entries: list[tuple[str, float]] = []
    for row in plan_rows:
        frac = float(row["effective_read_frac"])
        if frac <= 0.0:
            continue
        fasta = Path(row["fasta_path"])
        if fasta.exists():
            contigs = compute_contig_lengths(fasta)
            total_bp = sum(length for _, length in contigs)
            if total_bp > 0:
                for contig_id, length in contigs:
                    entries.append((contig_id, frac * (length / total_bp)))
                continue
        entries.append((str(row["accession"]), frac))

    # Re-normalise strictly to 1.0 to eliminate floating-point drift before InSilicoSeq validation.
    total = sum(v for _, v in entries)
    if total <= 0.0:
        return []
    scaled = [(cid, round(val / total, 10)) for cid, val in entries]
    drift = 1.0 - sum(v for _, v in scaled)
    cid0, val0 = scaled[0]
    scaled[0] = (cid0, round(val0 + drift, 10))
    return scaled


def render_insilicoseq_script(
    recipe: BiomeRecipe, plan_rows: list[dict], abundance_file: Path, out_prefix: str
) -> str:
    """Emit a portable Linux/HPC bash script to run InSilicoSeq (`iss generate`)."""
    active = [r for r in plan_rows if r["target_reads"] > 0]
    genomes_arg = " ".join(f'"{r["fasta_path"]}"' for r in active)
    frag = recipe.library_prep.fragmentation
    sim = recipe.simulation
    model = sim.model_profile if sim.model_profile in ("miseq", "hiseq", "novaseq") else "novaseq"

    lines = [
        "#!/usr/bin/env bash",
        f"# Generated by biomesmith.engine.plan_simulation ({recipe.metadata.name})",
        "set -euo pipefail",
        "",
        "iss generate \\",
        f"  --genomes {genomes_arg} \\",
        f'  --abundance_file "{abundance_file.as_posix()}" \\',
        f"  --model {model} \\",
        f"  --fragment-length {frag.mean_bp} \\",
        f"  --fragment-length-sd {frag.sd_bp} \\",
        f"  --n_reads {sim.total_reads} \\",
        f"  --seed {sim.seed} \\",
        "  --cpus 8 \\",
        f'  --output "{out_prefix}"',
        "",
    ]
    return "\n".join(lines)


def render_badread_script(recipe: BiomeRecipe, plan_rows: list[dict], out_fastq_gz: str) -> str:
    """Emit a portable Linux/HPC bash script running Badread per genome and merging outputs."""
    frag = recipe.library_prep.fragmentation
    sim = recipe.simulation
    chimera_pct = round(recipe.library_prep.amplification.chimera_rate * 100.0, 3)

    lines = [
        "#!/usr/bin/env bash",
        f"# Generated by biomesmith.engine.plan_simulation ({recipe.metadata.name})",
        "set -euo pipefail",
        "",
        f'OUT_FASTQ="{out_fastq_gz}"',
        'TMP_DIR="$(dirname "$OUT_FASTQ")/badread_parts"',
        'mkdir -p "$TMP_DIR"',
        "",
    ]
    for idx, row in enumerate(plan_rows):
        if row["target_bases"] <= 0:
            continue
        acc = row["accession"]
        lines.append(
            f'badread simulate --reference "{row["fasta_path"]}" '
            f'--quantity {row["target_bases"]} '
            f"--length {frag.mean_bp},{frag.sd_bp} "
            f"--chimeras {chimera_pct} "
            f"--seed {sim.seed + idx} "
            f'| gzip -c > "$TMP_DIR/{acc}.fastq.gz"'
        )
    lines.extend(
        [
            "",
            'cat "$TMP_DIR"/*.fastq.gz > "$OUT_FASTQ"',
            'rm -rf "$TMP_DIR"',
            "",
        ]
    )
    return "\n".join(lines)


def write_plan_tsv(plan_rows: list[dict], output_path: Path) -> None:
    """Write the ground-truth simulation plan TSV."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="\n") as handle:
        writer = csv.DictWriter(handle, fieldnames=PLAN_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(plan_rows)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build ground-truth simulation manifest and InSilicoSeq, Badread or Icarust runner files."
    )
    parser.add_argument("--recipe", type=Path, required=True, help="Validated BiomeRecipe YAML.")
    parser.add_argument("--lock", type=Path, required=True, help="Lockfile JSON from fetch_genomes.py.")
    parser.add_argument(
        "--backend",
        choices=("insilicoseq", "badread", "icarust"),
        default=None,
        help="Override simulation.backend from recipe (insilicoseq, badread or icarust).",
    )
    parser.add_argument("--out-dir", type=Path, required=True, help="Directory for plan & scripts.")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    recipe = load_recipe(args.recipe)
    lock = json.loads(args.lock.read_text(encoding="utf-8"))
    backend = args.backend or recipe.simulation.backend

    plan_rows = compute_simulation_plan(recipe, lock, backend=backend)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    plan_path = args.out_dir / "simulation_plan.tsv"
    write_plan_tsv(plan_rows, plan_path)

    if backend == "insilicoseq":
        abund_path = args.out_dir / "iss_abundance.tsv"
        abund_entries = build_insilicoseq_abundance(plan_rows)
        abund_path.write_text(
            "\n".join(f"{cid}\t{val:.10f}" for cid, val in abund_entries) + "\n",
            encoding="utf-8",
            newline="\n",
        )
        script_path = args.out_dir / "run_insilicoseq.sh"
        script_text = render_insilicoseq_script(
            recipe, plan_rows, abund_path, str((args.out_dir / recipe.metadata.name).as_posix())
        )
        script_path.write_text(script_text, encoding="utf-8", newline="\n")
    elif backend == "icarust":
        profile_path = args.out_dir / "icarust_profile.toml"
        toml_text, selected = render_icarust_toml(
            plan_rows,
            output_path=args.out_dir / "icarust_output",
            sample_name=recipe.metadata.name,
            mean_read_length=recipe.library_prep.fragmentation.mean_bp,
            seed=recipe.simulation.seed,
        )
        profile_path.write_text(toml_text, encoding="utf-8", newline="\n")
        script_path = args.out_dir / "run_icarust.sh"
        script_text = render_icarust_script(profile_path, selected_rows=selected)
        script_path.write_text(script_text, encoding="utf-8", newline="\n")
    else:
        script_path = args.out_dir / "run_badread.sh"
        script_text = render_badread_script(
            recipe, plan_rows, str((args.out_dir / f"{recipe.metadata.name}.fastq.gz").as_posix())
        )
        script_path.write_text(script_text, encoding="utf-8", newline="\n")

    print(f"Backend: {backend} | Plan -> {plan_path} | Script -> {script_path}")
    for row in plan_rows:
        print(
            f"  {row['accession']:<16}  eff={row['effective_read_frac']:>7.3%}  "
            f"reads={row['target_reads']:>8,}  depth={row['expected_depth_x']:>8.2f}x  {row['name']}"
        )


if __name__ == "__main__":
    main()
