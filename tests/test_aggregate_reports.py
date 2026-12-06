"""Offline unit tests for multi-run consensus aggregation with rare tail and spike-ins."""

from pathlib import Path
import tempfile
import unittest

from biomesmith.drafter.aggregate_reports import build_consensus_recipe, parse_spike_in

RUN_1 = """\
sample_id\tmolecule_type\tclassifier\tkingdom\trank\ttaxid\ttaxon_name\tclade_reads\trelative_abundance
ERR1\trna\tkraken2_or_mmseqs2\tbacteria\tS\t562\tEscherichia coli\t500\t0.50
ERR1\trna\tkraken2_or_mmseqs2\tfungi\tS\t4932\tSaccharomyces cerevisiae\t200\t0.20
ERR1\trna\tkraken2_or_mmseqs2\tviruses\tS\t12239\tPepper mild mottle virus\t100\t0.10
ERR1\trna\tkraken2_or_mmseqs2\tbacteria\tS\t28198\tArcobacter cryaerophilus\t5\t0.005
"""

RUN_2 = """\
sample_id\tmolecule_type\tclassifier\tkingdom\trank\ttaxid\ttaxon_name\tclade_reads\trelative_abundance
ERR2\trna\tkraken2_or_mmseqs2\tbacteria\tS\t562\tEscherichia coli\t600\t0.60
ERR2\trna\tkraken2_or_mmseqs2\tfungi\tS\t4932\tSaccharomyces cerevisiae\t150\t0.15
ERR2\trna\tkraken2_or_mmseqs2\tviruses\tS\t12239\tPepper mild mottle virus\t50\t0.05
"""


class TestAggregateReports(unittest.TestCase):
    def test_consensus_recipe_with_rare_tail_and_spike_in_validates(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            p1 = Path(tmpdir) / "r1.tsv"
            p2 = Path(tmpdir) / "r2.tsv"
            p1.write_text(RUN_1, encoding="utf-8")
            p2.write_text(RUN_2, encoding="utf-8")

            spike = parse_spike_in("Norovirus GII:122929:viruses:ssRNA+:0.001")
            recipe = build_consensus_recipe(
                [p1, p2],
                biome_key="wastewater",
                molecule_type="rna",
                top_n=3,
                min_prevalence=1.0,
                rare_tail_taxa=1,
                rare_tail_fraction=0.05,
                spike_ins=[spike],
            )

        self.assertAlmostEqual(sum(t.relative_abundance for t in recipe.taxa), 1.0, places=5)
        self.assertIn("fungi", recipe.kingdom_fractions)
        self.assertIn("viruses", recipe.kingdom_fractions)

        by_taxid = {t.taxid: t for t in recipe.taxa}
        self.assertEqual(set(by_taxid), {562, 4932, 12239, 28198, 122929})
        self.assertEqual(by_taxid[122929].role, "spike_in")
        self.assertAlmostEqual(by_taxid[122929].relative_abundance, 0.001)
        self.assertAlmostEqual(by_taxid[28198].relative_abundance, 0.05)  # rare-tail member

    def test_uncapped_top_n_zero_retains_all_qualifying_taxa(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            p1 = Path(tmpdir) / "r1.tsv"
            p2 = Path(tmpdir) / "r2.tsv"
            p1.write_text(RUN_1, encoding="utf-8")
            p2.write_text(RUN_2, encoding="utf-8")

            recipe = build_consensus_recipe(
                [p1, p2],
                biome_key="wastewater",
                molecule_type="rna",
                top_n=0,
                min_prevalence=0.5,
            )

        self.assertEqual(len(recipe.taxa), 4)
        self.assertAlmostEqual(sum(t.relative_abundance for t in recipe.taxa), 1.0, places=6)

    def test_rare_tail_never_exceeds_lowest_core_taxon(self) -> None:
        skewed = (
            "sample_id\tmolecule_type\tclassifier\tkingdom\trank\ttaxid\ttaxon_name\tclade_reads\trelative_abundance\n"
            "ERR1\tdna\tkraken2_or_mmseqs2\tbacteria\tS\t1597\tLacticaseibacillus paracasei\t99900\t0.999\n"
            "ERR1\tdna\tkraken2_or_mmseqs2\tbacteria\tS\t215221\tKomagataeibacillus rhaeticus\t20\t0.0002\n"
            "ERR1\tdna\tkraken2_or_mmseqs2\tbacteria\tS\t2495430\tCurtobacterium sp. Csp2\t5\t0.00005\n"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            p1 = Path(tmpdir) / "r1.tsv"
            p1.write_text(skewed, encoding="utf-8")
            recipe = build_consensus_recipe(
                [p1],
                biome_key="water_kefir",
                molecule_type="dna",
                top_n=2,
                min_prevalence=1.0,
                rare_tail_taxa=1,
                rare_tail_fraction=0.05,
            )

        by_taxid = {t.taxid: t.relative_abundance for t in recipe.taxa}
        self.assertLessEqual(by_taxid[2495430], by_taxid[215221] + 1e-9)

    def test_taxa_sorted_descending_and_exclude_taxid_works(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            p1 = Path(tmpdir) / "r1.tsv"
            p2 = Path(tmpdir) / "r2.tsv"
            p1.write_text(RUN_1, encoding="utf-8")
            p2.write_text(RUN_2, encoding="utf-8")
            recipe = build_consensus_recipe(
                [p1, p2],
                biome_key="seawater",
                molecule_type="rna",
                top_n=0,
                min_prevalence=0.5,
                exclude_taxids={562},
            )

        taxids = [t.taxid for t in recipe.taxa]
        self.assertNotIn(562, taxids)
        abunds = [t.relative_abundance for t in recipe.taxa]
        self.assertEqual(abunds, sorted(abunds, reverse=True))


if __name__ == "__main__":
    unittest.main()
