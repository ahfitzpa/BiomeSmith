"""Offline unit tests for ground-truth simulation manifests and InSilicoSeq/Badread scripts."""

from pathlib import Path
import tempfile
import unittest

from biomesmith.engine.plan_simulation import (
    build_insilicoseq_abundance,
    compute_simulation_plan,
    render_badread_script,
    render_insilicoseq_script,
)
from biomesmith.schema import BiomeRecipe


def make_test_recipe(molecule_target: str = "total_nucleic_acid", depletion: float = 0.0) -> BiomeRecipe:
    return BiomeRecipe.model_validate(
        {
            "metadata": {"name": "unit_sim"},
            "biome": {"label": "Test biome"},
            "kingdom_fractions": {"host_or_eukaryote": 0.8, "bacteria": 0.15, "viruses": 0.05},
            "taxa": [
                {
                    "name": "Crassostrea gigas",
                    "taxid": 29159,
                    "kingdom": "host_or_eukaryote",
                    "nucleic_acid": "dsDNA",
                    "relative_abundance": 0.8,
                    "role": "host_background",
                },
                {
                    "name": "Vibrio parahaemolyticus",
                    "taxid": 670,
                    "kingdom": "bacteria",
                    "nucleic_acid": "dsDNA",
                    "relative_abundance": 0.15,
                    "role": "baseline",
                },
                {
                    "name": "Norovirus GII",
                    "taxid": 122929,
                    "kingdom": "viruses",
                    "nucleic_acid": "ssRNA+",
                    "relative_abundance": 0.05,
                    "role": "target_pathogen",
                },
            ],
            "library_prep": {
                "molecule_target": molecule_target,
                "host_depletion_efficiency": depletion,
                "fragmentation": {"mean_bp": 1000, "sd_bp": 200, "min_bp": 100},
                "amplification": {"method": "none", "cycles": 0, "chimera_rate": 0.01},
            },
            "simulation": {
                "platform": "illumina",
                "backend": "insilicoseq",
                "model_profile": "novaseq",
                "total_reads": 10_000,
                "seed": 42,
            },
        }
    )


TEST_LOCK = {
    "taxa": [
        {"taxid": 29159, "accession": "GCF_HOST", "genome_length_bp": 600_000_000, "fasta_path": None},
        {"taxid": 670, "accession": "GCF_VIBRIO", "genome_length_bp": 5_000_000, "fasta_path": None},
        {"taxid": 122929, "accession": "NC_039477.1", "genome_length_bp": 7500, "fasta_path": None},
    ]
}


class TestPlanSimulation(unittest.TestCase):
    def test_host_depletion_renormalizes_and_enriches_microbes(self) -> None:
        # 80% host with 75% depletion -> raw host weight 0.20; total remaining = 0.20 + 0.15 + 0.05 = 0.40
        recipe = make_test_recipe(molecule_target="total_nucleic_acid", depletion=0.75)
        plan = compute_simulation_plan(recipe, TEST_LOCK, backend="badread")
        by_taxid = {r["taxid"]: r for r in plan}

        self.assertAlmostEqual(by_taxid[29159]["effective_read_frac"], 0.50, places=4)
        self.assertAlmostEqual(by_taxid[670]["effective_read_frac"], 0.375, places=4)
        self.assertAlmostEqual(by_taxid[122929]["effective_read_frac"], 0.125, places=4)
        self.assertEqual(by_taxid[122929]["target_reads"], 1250)

    def test_dna_library_drops_rna_viruses(self) -> None:
        recipe = make_test_recipe(molecule_target="dna", depletion=0.0)
        plan = compute_simulation_plan(recipe, TEST_LOCK, backend="insilicoseq")
        by_taxid = {r["taxid"]: r for r in plan}
        self.assertEqual(by_taxid[122929]["target_reads"], 0)
        self.assertAlmostEqual(sum(r["effective_read_frac"] for r in plan), 1.0, places=5)

    def test_insilicoseq_splits_abundance_proportionally_across_contigs(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            fa = Path(tmpdir) / "vibrio.fna"
            fa.write_text(">chr1\n" + "A" * 300 + "\n>chr2\n" + "C" * 100 + "\n", encoding="utf-8")
            plan_rows = [
                {"accession": "GCF_VIBRIO", "fasta_path": str(fa), "effective_read_frac": 1.0, "target_reads": 100}
            ]
            abund = dict(build_insilicoseq_abundance(plan_rows))
        self.assertAlmostEqual(abund["chr1"], 0.75, places=6)
        self.assertAlmostEqual(abund["chr2"], 0.25, places=6)

    def test_renders_valid_insilicoseq_and_badread_scripts(self) -> None:
        recipe = make_test_recipe()
        plan_iss = compute_simulation_plan(recipe, TEST_LOCK, backend="insilicoseq")
        iss_script = render_insilicoseq_script(recipe, plan_iss, Path("out/iss_abundance.tsv"), "out/unit")
        self.assertIn("iss generate", iss_script)
        self.assertIn("--fragment-length 1000", iss_script)

        plan_br = compute_simulation_plan(recipe, TEST_LOCK, backend="badread")
        br_script = render_badread_script(recipe, plan_br, "out/unit.fastq.gz")
        self.assertEqual(br_script.count("badread simulate"), 3)
        self.assertIn("--chimeras 1.0", br_script)

    def test_skipped_oversized_genomes_are_excluded_and_renormalised(self) -> None:
        recipe = make_test_recipe()
        lock = {
            "taxa": [
                {
                    "taxid": 29159,
                    "accession": "GCF_HOST",
                    "genome_length_bp": 600_000_000,
                    "status": "skipped_gt_250mb",
                    "fasta_path": None,
                },
                {
                    "taxid": 670,
                    "accession": "GCF_VIBRIO",
                    "genome_length_bp": 5_000_000,
                    "status": "ready",
                    "fasta_path": "genomes/GCF_VIBRIO.fna",
                },
                {
                    "taxid": 122929,
                    "accession": "NC_039477.1",
                    "genome_length_bp": 7500,
                    "status": "ready",
                    "fasta_path": "genomes/NC_039477.1.fna",
                },
            ]
        }
        plan = compute_simulation_plan(recipe, lock, backend="insilicoseq")
        by_taxid = {r["taxid"]: r for r in plan}
        self.assertEqual(by_taxid[29159]["target_reads"], 0)
        self.assertAlmostEqual(by_taxid[670]["effective_read_frac"], 0.75, places=4)
        self.assertAlmostEqual(by_taxid[122929]["effective_read_frac"], 0.25, places=4)
        iss_script = render_insilicoseq_script(recipe, plan, Path("out/iss_abundance.tsv"), "out/unit")
        self.assertNotIn("GCF_HOST", iss_script)


if __name__ == "__main__":
    unittest.main()
