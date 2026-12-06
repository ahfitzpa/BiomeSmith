"""Offline unit tests for the unified BiomeSmith CLI."""

from pathlib import Path
import tempfile
import unittest

from typer.testing import CliRunner

from biomesmith.cli import app

REPO_ROOT = Path(__file__).resolve().parents[1]
EXAMPLES_DIR = REPO_ROOT / "recipes" / "examples"


class TestUnifiedCli(unittest.TestCase):
    def setUp(self) -> None:
        self.runner = CliRunner()

    def test_top_level_help_lists_all_subcommands(self) -> None:
        result = self.runner.invoke(app, ["--help"])
        self.assertEqual(result.exit_code, 0)
        for cmd in (
            "list-biomes",
            "validate",
            "discover",
            "subsample",
            "parse-report",
            "aggregate",
            "fetch",
            "plan",
        ):
            self.assertIn(cmd, result.stdout)

    def test_list_biomes_includes_fermented_food(self) -> None:
        result = self.runner.invoke(app, ["list-biomes"])
        self.assertEqual(result.exit_code, 0)
        self.assertIn("fermented_food", result.stdout)
        self.assertIn("root:Engineered:Food production", result.stdout)

    def test_validate_starter_recipe(self) -> None:
        result = self.runner.invoke(
            app, ["validate", str(EXAMPLES_DIR / "wastewater_influent.yaml")]
        )
        self.assertEqual(result.exit_code, 0)
        self.assertIn("VALID:", result.stdout)

    def test_parse_report_and_aggregate_via_unified_cli(self) -> None:
        kraken = (
            "10.00\t100\t100\tU\t0\tunclassified\n"
            "90.00\t900\t0\tR\t1\troot\n"
            "60.00\t600\t0\tD\t2\t  Bacteria\n"
            "60.00\t600\t600\tS\t1584\t    Lactobacillus plantarum\n"
            "30.00\t300\t0\tD\t2759\t  Eukaryota\n"
            "30.00\t300\t0\tK\t4751\t    Fungi\n"
            "30.00\t300\t300\tS\t4932\t      Saccharomyces cerevisiae\n"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            krep = tmp / "ferm.kreport"
            parsed = tmp / "ferm.tsv"
            recipe_out = tmp / "ferm.yaml"
            krep.write_text(kraken, encoding="utf-8")

            r1 = self.runner.invoke(
                app,
                [
                    "parse-report",
                    "--report",
                    str(krep),
                    "--sample-id",
                    "ERR1",
                    "--molecule",
                    "dna",
                    "--out",
                    str(parsed),
                ],
            )
            self.assertEqual(r1.exit_code, 0, r1.stdout)

            r2 = self.runner.invoke(
                app,
                [
                    "aggregate",
                    "--reports",
                    str(parsed),
                    "--biome",
                    "fermented_food",
                    "--molecule",
                    "dna",
                    "--out",
                    str(recipe_out),
                ],
            )
            self.assertEqual(r2.exit_code, 0, r2.stdout)

            r3 = self.runner.invoke(app, ["validate", str(recipe_out)])
            self.assertEqual(r3.exit_code, 0, r3.stdout)
            self.assertIn("VALID:", r3.stdout)


if __name__ == "__main__":
    unittest.main()
