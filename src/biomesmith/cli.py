"""BiomeSmith command-line interface."""

from __future__ import annotations

from pathlib import Path
import typer

from biomesmith.drafter.presets import BIOME_PRESETS
from biomesmith.schema import load_recipe

app = typer.Typer(
    name="biomesmith",
    help="Recipe-driven synthetic biome & metagenomic sample simulator.",
    no_args_is_help=True,
)


@app.command()
def validate(recipe_path: Path = typer.Argument(..., exists=True, readable=True)) -> None:
    """Validate a BiomeSmith YAML recipe and run scientific/provenance audits."""
    recipe = load_recipe(recipe_path)
    typer.echo(f"VALID: {recipe.metadata.name} ({recipe.biome.label})")
    typer.echo(f"  Taxa: {len(recipe.taxa)} | Platform: {recipe.simulation.platform} ({recipe.simulation.backend})")
    typer.echo(
        "  Kingdoms: "
        + ", ".join(f"{k}={v:.1%}" for k, v in recipe.kingdom_fractions.items())
    )
    warnings = recipe.audit()
    if warnings:
        typer.echo("\nAudit Warnings:")
        for w in warnings:
            typer.echo(f"  - {w}")
    else:
        typer.echo("\nAudit: No warnings.")


@app.command("list-biomes")
def list_biomes() -> None:
    """List built-in environmental & host-associated biome presets."""
    for preset in BIOME_PRESETS.values():
        typer.echo(f"{preset.key:12s}  {preset.envo_id:14s}  {preset.mgnify_lineage}")
        typer.echo(f"              {preset.label}: {preset.matrix_notes}\n")


if __name__ == "__main__":
    app()
