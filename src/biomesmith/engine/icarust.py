"""Convert a BiomeSmith simulation_plan.tsv into an Icarust TOML profile for ONT Readfish.

Drives real-time Oxford Nanopore R10.4.1 (or R9) adaptive sampling simulations in Icarust
(https://github.com/LooseLab/Icarust) directly from any BiomeSmith recipe and genome cache.

Run directly:
    biomesmith icarust \\
        --plan data/sim/wastewater_ont/simulation_plan.tsv \\
        --out-dir data/sim/wastewater_icarust \\
        --pore-type R10 --mean-read-length 4000 --target-yield 500000000
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from pathlib import Path

DEFAULT_KEEP_ROLES = ("target_pathogen", "spike_in")
DEFAULT_R10_FLOWCELL = "FLO-MIN114"
DEFAULT_R9_FLOWCELL = "FLO-MIN106"
DEFAULT_FALLBACK_YIELD_BP = 500_000_000


def _toml_str(value: str) -> str:
    """Format a Python string as a properly escaped TOML basic string."""
    return json.dumps(value, ensure_ascii=False)


def sanitize_sample_name(accession: str, name: str) -> str:
    """Build a unique, TOML-safe sample identifier from an accession and species name."""
    clean_acc = re.sub(r"[^A-Za-z0-9._-]+", "_", accession.strip()).strip("_")
    clean_name = re.sub(r"[^A-Za-z0-9]+", "_", name.strip()).strip("_")
    combined = f"{clean_acc}_{clean_name}" if clean_acc and clean_name else (clean_acc or clean_name)
    return combined[:96] or "taxon"


def default_sample_rate(pore_type: str, nucleotide_type: str) -> int:
    """Return standard ONT sampling rate (Hz): 5000 for R10 DNA, 4000 for R9 DNA, 3000 for RNA."""
    if nucleotide_type.upper() == "RNA":
        return 3000
    return 5000 if pore_type.upper() == "R10" else 4000


def default_flowcell_name(pore_type: str) -> str:
    """Return a default ONT flow-cell product code matching the pore chemistry."""
    return DEFAULT_R10_FLOWCELL if pore_type.upper() == "R10" else DEFAULT_R9_FLOWCELL


def load_simulation_plan(plan_tsv: Path) -> list[dict]:
    """Read a BiomeSmith simulation_plan.tsv into typed row dictionaries."""
    rows: list[dict] = []
    with plan_tsv.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for raw in reader:
            rows.append(
                {
                    "taxid": int(raw["taxid"]),
                    "name": raw["name"].strip(),
                    "kingdom": raw["kingdom"].strip(),
                    "role": raw.get("role", "baseline").strip() or "baseline",
                    "accession": raw["accession"].strip(),
                    "fasta_path": raw["fasta_path"].strip(),
                    "genome_length_bp": int(raw.get("genome_length_bp") or 0),
                    "raw_abundance": float(raw.get("raw_abundance") or 0.0),
                    "effective_read_frac": float(raw["effective_read_frac"]),
                    "target_reads": int(raw.get("target_reads") or 0),
                    "target_bases": int(raw.get("target_bases") or 0),
                    "expected_depth_x": float(raw.get("expected_depth_x") or 0.0),
                }
            )
    if not rows:
        raise ValueError(f"No rows found in simulation plan: {plan_tsv}")
    return rows


def select_active_rows(
    plan_rows: list[dict],
    top_n: int = 0,
    min_fraction: float = 0.0,
    keep_roles: tuple[str, ...] = DEFAULT_KEEP_ROLES,
) -> list[dict]:
    """Select active taxa for Icarust, always preserving target_pathogen and spike_in roles."""
    active = [row for row in plan_rows if float(row.get("effective_read_frac", 0.0)) > 0.0]
    if not active:
        raise ValueError("Simulation plan contains no taxa with effective_read_frac > 0.")

    protected_roles = {r.strip().lower() for r in keep_roles if r.strip()}
    protected = [row for row in active if str(row.get("role", "")).lower() in protected_roles]
    background = [row for row in active if str(row.get("role", "")).lower() not in protected_roles]

    if min_fraction > 0.0:
        background = [row for row in background if float(row["effective_read_frac"]) >= min_fraction]

    background.sort(key=lambda r: float(r["effective_read_frac"]), reverse=True)
    if top_n > 0:
        background = background[:top_n]

    combined = background + protected
    combined.sort(key=lambda r: float(r["effective_read_frac"]), reverse=True)
    return combined


def compute_integer_weights(rows: list[dict], weight_scale: int = 100_000) -> list[int]:
    """Convert effective read fractions into positive integer weights required by Icarust."""
    if not rows:
        return []
    fracs = [float(r["effective_read_frac"]) for r in rows]
    total = sum(fracs)
    if total <= 0.0:
        raise ValueError("Selected taxa have zero total effective_read_frac.")
    norm = [f / total for f in fracs]

    if weight_scale <= 0:
        min_pos = min(f for f in norm if f > 0.0)
        scale = min(max(100_000, math.ceil(1.0 / min_pos)), 10_000_000)
    else:
        scale = weight_scale

    return [max(1, int(round(f * scale))) for f in norm]


def resolve_genome_path(
    fasta_path: str,
    genomes_dir: Path | None = None,
    resolve_paths: bool = False,
) -> Path:
    """Resolve a genome FASTA path, optionally remapping to genomes_dir or absolute path."""
    path = Path(fasta_path)
    if genomes_dir is not None:
        path = genomes_dir / path.name
    if resolve_paths:
        path = path.resolve()
    return path


def render_icarust_toml(
    plan_rows: list[dict],
    *,
    output_path: Path,
    sample_name: str,
    experiment_name: str = "biomesmith_adaptive",
    pore_type: str = "R10",
    nucleotide_type: str = "DNA",
    mean_read_length: int = 4000,
    target_yield: int | None = None,
    working_pore_percent: int = 85,
    sample_rate: int | None = None,
    flowcell_name: str | None = None,
    device_id: str = "MN12345",
    position: str = "MS00001",
    seed: int = 42,
    weight_scale: int = 100_000,
    top_n: int = 0,
    min_fraction: float = 0.0,
    keep_roles: tuple[str, ...] = DEFAULT_KEEP_ROLES,
    genomes_dir: Path | None = None,
    resolve_paths: bool = False,
    check_genomes: bool = False,
) -> tuple[str, list[dict]]:
    """Render an Icarust simulation profile TOML string and return (toml_text, selected_rows)."""
    pore = pore_type.upper()
    nuc = nucleotide_type.upper()
    if pore not in ("R10", "R9"):
        raise ValueError(f"pore_type must be 'R10' or 'R9' (got '{pore_type}').")
    if nuc not in ("DNA", "RNA"):
        raise ValueError(f"nucleotide_type must be 'DNA' or 'RNA' (got '{nucleotide_type}').")
    if nuc == "RNA" and pore != "R9":
        raise ValueError(
            "Icarust native RNA simulation requires pore_type='R9' with a transcriptome FASTA; "
            "for R10.4.1 cDNA sequencing use nucleotide_type='DNA' with pore_type='R10'."
        )
    if not (1 <= working_pore_percent <= 100):
        raise ValueError(f"working_pore_percent must be in 1..100 (got {working_pore_percent}).")
    if mean_read_length <= 0:
        raise ValueError(f"mean_read_length must be positive (got {mean_read_length}).")

    selected = select_active_rows(
        plan_rows, top_n=top_n, min_fraction=min_fraction, keep_roles=keep_roles
    )
    weights = compute_integer_weights(selected, weight_scale=weight_scale)

    computed_yield = sum(int(r.get("target_bases") or 0) for r in selected)
    yield_bp = target_yield if target_yield is not None else (computed_yield or DEFAULT_FALLBACK_YIELD_BP)
    if yield_bp <= 0:
        raise ValueError(f"target_yield must be positive (got {yield_bp}).")

    rate_hz = sample_rate if sample_rate is not None else default_sample_rate(pore, nuc)
    flowcell = flowcell_name or default_flowcell_name(pore)
    resolved_out = output_path.resolve() if resolve_paths else output_path

    lines = [
        "# Generated by biomesmith.engine.icarust for LooseLab/Icarust + Readfish",
        f"# Active taxa: {len(selected)} | Pore: {pore} | Molecule: {nuc}",
        f"output_path = {_toml_str(resolved_out.as_posix())}",
        f"target_yield = {yield_bp}",
        f"global_mean_read_length = {mean_read_length}",
        f"working_pore_percent = {working_pore_percent}",
        f"pore_type = {_toml_str(pore)}",
        f"nucleotide_type = {_toml_str(nuc)}",
        f"sample_rate = {rate_hz}",
        f"random_seed = {seed}",
        "",
        "[parameters]",
        f"sample_name = {_toml_str(sample_name)}",
        f"experiment_name = {_toml_str(experiment_name)}",
        f"flowcell_name = {_toml_str(flowcell)}",
        f"device_id = {_toml_str(device_id)}",
        f"position = {_toml_str(position)}",
        "",
    ]

    used_names: set[str] = set()
    for row, weight in zip(selected, weights):
        genome_path = resolve_genome_path(
            str(row["fasta_path"]), genomes_dir=genomes_dir, resolve_paths=resolve_paths
        )
        if check_genomes and not genome_path.exists():
            raise FileNotFoundError(
                f"Reference genome FASTA not found for {row['accession']} ({row['name']}): {genome_path}"
            )

        base_name = sanitize_sample_name(str(row["accession"]), str(row["name"]))
        sample_id = base_name
        suffix = 2
        while sample_id in used_names:
            sample_id = f"{base_name}_{suffix}"
            suffix += 1
        used_names.add(sample_id)

        genome_bp = int(row.get("genome_length_bp") or 0)
        sample_read_len = min(mean_read_length, genome_bp) if genome_bp > 0 else mean_read_length

        lines.append(
            f"# taxid={row['taxid']} | kingdom={row['kingdom']} | role={row['role']} | "
            f"effective_read_frac={float(row['effective_read_frac']):.6f}"
        )
        lines.append("[[sample]]")
        lines.append(f"name = {_toml_str(sample_id)}")
        lines.append(f"input_genome = {_toml_str(genome_path.as_posix())}")
        if sample_read_len < mean_read_length:
            lines.append(f"mean_read_length = {sample_read_len}")
        lines.append(f"weight = {weight}")
        lines.append("")

    return "\n".join(lines), selected


def render_icarust_script(
    profile_toml: Path,
    *,
    config_ini: str = "config.ini",
    position: str = "MS00001",
    selected_rows: list[dict],
) -> str:
    """Emit a portable Linux/HPC bash script to launch Icarust for Readfish adaptive sampling."""
    targets = [
        f"{r['accession']} ({r['name']}, role={r['role']})"
        for r in selected_rows
        if str(r.get("role", "")).lower() in {"target_pathogen", "spike_in"}
    ]
    lines = [
        "#!/usr/bin/env bash",
        "# Generated by biomesmith.engine.icarust",
        f"# Connect Readfish to simulated position: --device {position}",
    ]
    if targets:
        lines.append("# Suggested Readfish target_pathogen / spike_in references:")
        for item in targets:
            lines.append(f"#   - {item}")
    lines.extend(
        [
            "set -euo pipefail",
            "",
            f'PROFILE_TOML="{profile_toml.as_posix()}"',
            f'ICARUST_CONFIG="${{ICARUST_CONFIG:-{config_ini}}}"',
            "",
            'if ! command -v icarust >/dev/null 2>&1; then',
            '  echo "Error: icarust binary not found on PATH (see https://github.com/LooseLab/Icarust)." >&2',
            "  exit 1",
            "fi",
            "",
            'icarust -s "$PROFILE_TOML" -c "$ICARUST_CONFIG"',
            "",
        ]
    )
    return "\n".join(lines)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Convert BiomeSmith simulation_plan.tsv into an Icarust TOML profile for Readfish."
    )
    parser.add_argument("--plan", type=Path, required=True, help="Input simulation_plan.tsv from biomesmith plan.")
    parser.add_argument("--out-dir", type=Path, required=True, help="Directory for icarust_profile.toml and run_icarust.sh.")
    parser.add_argument(
        "--output-path",
        type=Path,
        default=None,
        help="Directory where Icarust writes simulated POD5/FAST5 reads (default: <out-dir>/icarust_output).",
    )
    parser.add_argument(
        "--genomes-dir",
        type=Path,
        default=None,
        help="Optional directory override for reference *.fna paths listed in simulation_plan.tsv.",
    )
    parser.add_argument(
        "--resolve-paths",
        action="store_true",
        help="Write absolute paths for input_genome and output_path in icarust_profile.toml.",
    )
    parser.add_argument(
        "--check-genomes",
        action="store_true",
        help="Verify every referenced genome FASTA exists on disk before writing the profile.",
    )
    parser.add_argument("--pore-type", choices=("R10", "R9"), default="R10", help="ONT pore chemistry (default: R10).")
    parser.add_argument(
        "--nucleotide-type",
        choices=("DNA", "RNA"),
        default="DNA",
        help="Nucleic acid mode: DNA (including R10.4.1 cDNA) or native RNA (R9 only).",
    )
    parser.add_argument("--mean-read-length", type=int, default=4000, help="Global mean read length in bp (default: 4000).")
    parser.add_argument("--target-yield", type=int, default=None, help="Total target yield in bases (default: plan sum).")
    parser.add_argument("--working-pore-percent", type=int, default=85, help="Starting active pores percentage (default: 85).")
    parser.add_argument("--sample-rate", type=int, default=None, help="Sampling rate in Hz (default: 5000 for R10 DNA).")
    parser.add_argument("--flowcell-name", default=None, help="ONT flow-cell code (default: FLO-MIN114 for R10).")
    parser.add_argument("--device-id", default="MN12345", help="Simulated MinKNOW device ID.")
    parser.add_argument("--position", default="MS00001", help="Simulated position name matched by Readfish --device.")
    parser.add_argument("--sample-name", default=None, help="Sample name metadata (default: plan folder name).")
    parser.add_argument("--experiment-name", default="biomesmith_adaptive", help="Experiment name metadata.")
    parser.add_argument("--config-ini", default="config.ini", help="Icarust sequencer config.ini path in run_icarust.sh.")
    parser.add_argument(
        "--weight-scale",
        type=int,
        default=100_000,
        help="Integer weight budget across samples (0 = adaptive to rarest taxon; default: 100000).",
    )
    parser.add_argument(
        "--top-n",
        type=int,
        default=0,
        help="Optional cap on background taxa (0 = uncapped; target_pathogen and spike_in are always retained).",
    )
    parser.add_argument("--min-fraction", type=float, default=0.0, help="Optional minimum effective_read_frac for background taxa.")
    parser.add_argument("--seed", type=int, default=42, help="Random seed for Icarust.")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    plan_rows = load_simulation_plan(args.plan)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    output_path = args.output_path or (args.out_dir / "icarust_output")
    sample_name = args.sample_name or args.plan.parent.name or args.plan.stem

    toml_text, selected = render_icarust_toml(
        plan_rows,
        output_path=output_path,
        sample_name=sample_name,
        experiment_name=args.experiment_name,
        pore_type=args.pore_type,
        nucleotide_type=args.nucleotide_type,
        mean_read_length=args.mean_read_length,
        target_yield=args.target_yield,
        working_pore_percent=args.working_pore_percent,
        sample_rate=args.sample_rate,
        flowcell_name=args.flowcell_name,
        device_id=args.device_id,
        position=args.position,
        seed=args.seed,
        weight_scale=args.weight_scale,
        top_n=args.top_n,
        min_fraction=args.min_fraction,
        genomes_dir=args.genomes_dir,
        resolve_paths=args.resolve_paths,
        check_genomes=args.check_genomes,
    )

    profile_path = args.out_dir / "icarust_profile.toml"
    profile_path.write_text(toml_text, encoding="utf-8", newline="\n")

    script_path = args.out_dir / "run_icarust.sh"
    script_text = render_icarust_script(
        profile_path,
        config_ini=args.config_ini,
        position=args.position,
        selected_rows=selected,
    )
    script_path.write_text(script_text, encoding="utf-8", newline="\n")

    print(
        f"Icarust profile written ({len(selected)} samples, {args.pore_type}/{args.nucleotide_type}) -> {profile_path}"
    )
    print(f"Runner script -> {script_path}")


if __name__ == "__main__":
    main()
