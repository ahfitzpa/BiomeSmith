"""Unit tests for BiomeSmith recipe schema validation and scientific audits."""

from pathlib import Path
import unittest

from pydantic import ValidationError

from biomesmith.drafter.presets import BIOME_PRESETS
from biomesmith.schema import BiomeRecipe, load_recipe

REPO_ROOT = Path(__file__).resolve().parents[1]
EXAMPLES_DIR = REPO_ROOT / "recipes" / "examples"


class TestBiomeRecipeSchema(unittest.TestCase):
    def test_wastewater_example_valid(self) -> None:
        recipe = load_recipe(EXAMPLES_DIR / "wastewater_influent.yaml")
        self.assertEqual(recipe.biome.envo_id, "ENVO:00002001")
        self.assertAlmostEqual(sum(t.relative_abundance for t in recipe.taxa), 1.0, places=4)
        self.assertEqual(recipe.audit(), [])

    def test_shellfish_example_valid(self) -> None:
        recipe = load_recipe(EXAMPLES_DIR / "shellfish_digestive_tissue.yaml")
        self.assertEqual(recipe.simulation.platform, "ont_drs")
        self.assertAlmostEqual(recipe.kingdom_fractions["host_or_eukaryote"], 0.92, places=4)
        self.assertEqual(recipe.audit(), [])

    def test_rejects_mismatched_kingdom_sum(self) -> None:
        recipe = load_recipe(EXAMPLES_DIR / "wastewater_influent.yaml")
        data = recipe.model_dump()
        data["kingdom_fractions"]["bacteria"] = 0.50  # breaks sum == 1.0
        with self.assertRaises(ValidationError):
            BiomeRecipe.model_validate(data)

    def test_audit_flags_16s_only_evidence(self) -> None:
        recipe = load_recipe(EXAMPLES_DIR / "wastewater_influent.yaml")
        for taxon in recipe.taxa:
            for ev in taxon.evidence:
                ev.assay_type = "16s_amplicon"
        warnings = recipe.audit()
        self.assertTrue(any("amplicon assays" in w for w in warnings))

    def test_builtin_presets_cover_target_environments(self) -> None:
        expected = {"wastewater", "shellfish", "river", "lake", "seawater", "soil", "human_gut"}
        self.assertTrue(expected.issubset(set(BIOME_PRESETS.keys())))


if __name__ == "__main__":
    unittest.main()
