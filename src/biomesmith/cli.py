"""Unified BiomeSmith command-line interface."""

from __future__ import annotations

from pathlib import Path
import typer

from biomesmith.drafter import aggregate_reports, mgnify, parse_reports, subsample_sra
from biomesmith.drafter.presets import BIOME_PRESETS
from biomesmith.engine import fetch_genomes, icarust, plan_simulation
from biomesmith.schema import load_recipe

PASSTHROUGH_CTX = {
    "allow_extra_args": True,
    "ignore_unknown_options": True,
    "help_option_names": [],
}

app = typer.Typer(
    name="biomesmith",
    help="Recipe-driven ground-truth biome and metagenomic sample simulator.",
    no_args_is_help=True,
)


@app.command("list-biomes")
def list_biomes() -> None:
    """List built-in environmental and host-associated biome presets."""
    for preset in BIOME_PRESETS.values():
        typer.echo(f"{preset.key:15s}  {preset.envo_id:14s}  {preset.mgnify_lineage}")
        typer.echo(f"                 {preset.label}: {preset.matrix_notes}\n")


@app.command()
def validate(recipe_path: Path = typer.Argument(..., exists=True, readable=True)) -> None:
    """Validate a BiomeSmith YAML recipe and run scientific provenance audits."""
    recipe = load_recipe(recipe_path)
    typer.echo(f"VALID: {recipe.metadata.name} ({recipe.biome.label})")
    typer.echo(
        f"  Taxa: {len(recipe.taxa)} | Platform: {recipe.simulation.platform} ({recipe.simulation.backend})"
    )
    typer.echo(
        "  Kingdoms: "
        + ", ".join(f"{k}={v:.1%}" for k, v in recipe.kingdom_fractions.items())
    )
    warnings = recipe.audit()
    if warnings:
        typer.echo("\nAudit warnings:")
        for w in warnings:
            typer.echo(f"  - {w}")
    else:
        typer.echo("\nAudit: No warnings.")


@app.command(context_settings=PASSTHROUGH_CTX)
def discover(ctx: typer.Context) -> None:
    """Discover DNA or RNA shotgun studies and ENA runs from MGnify v2."""
    mgnify.main(ctx.args or ["--help"])


@app.command(context_settings=PASSTHROUGH_CTX)
def subsample(ctx: typer.Context) -> None:
    """Generate a stratified random SRA block subsampling script across runs."""
    subsample_sra.main(ctx.args or ["--help"])


@app.command("parse-report", context_settings=PASSTHROUGH_CTX)
def parse_report_cmd(ctx: typer.Context) -> None:
    """Parse Kraken2, MMseqs2 or Bracken taxonomy reports into a tidy TSV."""
    parse_reports.main(ctx.args or ["--help"])


@app.command(context_settings=PASSTHROUGH_CTX)
def aggregate(ctx: typer.Context) -> None:
    """Pool parsed multi-run taxonomy reports into a validated recipe.yaml."""
    aggregate_reports.main(ctx.args or ["--help"])


@app.command(context_settings=PASSTHROUGH_CTX)
def fetch(ctx: typer.Context) -> None:
    """Resolve and download NCBI reference genomes and write recipe.lock.json."""
    fetch_genomes.main(ctx.args or ["--help"])


@app.command(context_settings=PASSTHROUGH_CTX)
def plan(ctx: typer.Context) -> None:
    """Write ground-truth simulation_plan.tsv and InSilicoSeq, Badread or Icarust files."""
    plan_simulation.main(ctx.args or ["--help"])


@app.command("icarust", context_settings=PASSTHROUGH_CTX)
def icarust_cmd(ctx: typer.Context) -> None:
    """Convert simulation_plan.tsv and reference FASTAs into an Icarust TOML profile for Readfish."""
    icarust.main(ctx.args or ["--help"])


if __name__ == "__main__":
    app()
