"""Offline unit tests for the BiomeSmith -> Icarust TOML profile adapter."""

import json
from pathlib import Path
import tempfile
import unittest

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.10 fallback
    tomllib = None

from typer.testing import CliRunner

from biomesmith.cli import app
from biomesmith.engine.icarust import (
    compute_integer_weights,
    load_simulation_plan,
    render_icarust_script,
    render_icarust_toml,
    select_active_rows,
)
from biomesmith.engine.plan_simulation import compute_simulation_plan, write_plan_tsv
from biomesmith.schema import BiomeRecipe


def make_plan_rows() -> list[dict]:
    return [
        {
            "taxid": 562,
            "name": "Escherichia coli",
            "kingdom": "bacteria",
            "role": "baseline",
            "accession": "GCF_000005845.2",
            "fasta_path": "genomes/GCF_000005845.2.fna",
            "genome_length_bp": 4_641_652,
            "raw_abundance": 0.70,
            "effective_read_frac": 0.70,
            "target_reads": 70_000,
            "target_bases": 280_000_000,
            "expected_depth_x": 60.32,
        },
        {
            "taxid": 820,
            "name": "Bacteroides uniformis",
            "kingdom": "bacteria",
            "role": "baseline",
            "accession": "GCF_000154205.1",
            "fasta_path": "genomes/GCF_000154205.1.fna",
            "genome_length_bp": 4_700_000,
            "raw_abundance": 0.2999,
            "effective_read_frac": 0.2999,
            "target_reads": 29_990,
            "target_bases": 119_960_000,
            "expected_depth_x": 25.52,
        },
        {
            "taxid": 122929,
            "name": "Norovirus GII",
            "kingdom": "viruses",
            "role": "spike_in",
            "accession": "NC_039477.1",
            "fasta_path": "genomes/NC_039477.1.fna",
            "genome_length_bp": 7_556,
            "raw_abundance": 0.0001,
            "effective_read_frac": 0.0001,
            "target_reads": 10,
            "target_bases": 40_000,
            "expected_depth_x": 5.29,
        },
        {
            "taxid": 9606,
            "name": "Homo sapiens",
            "kingdom": "host_or_eukaryote",
            "role": "host_background",
            "accession": "GCF_000001405.40",
            "fasta_path": "genomes/GCF_000001405.40.fna",
            "genome_length_bp": 3_099_441_038,
            "raw_abundance": 0.0,
            "effective_read_frac": 0.0,
            "target_reads": 0,
            "target_bases": 0,
            "expected_depth_x": 0.0,
        },
    ]


class TestIcarustAdapter(unittest.TestCase):
    def test_renders_valid_r10_toml_with_short_genome_read_length_cap(self) -> None:
        rows = make_plan_rows()
        toml_text, selected = render_icarust_toml(
            rows,
            output_path=Path("sim/icarust_output"),
            sample_name="wastewater_r10",
            pore_type="R10",
            nucleotide_type="DNA",
            mean_read_length=10_000,
            position="MS00001",
            seed=42,
        )

        # Inactive zero-abundance host row is dropped; 3 active taxa remain.
        self.assertEqual(len(selected), 3)
        self.assertIn('pore_type = "R10"', toml_text)
        self.assertIn('nucleotide_type = "DNA"', toml_text)
        self.assertIn("sample_rate = 5000", toml_text)
        self.assertIn('flowcell_name = "FLO-MIN114"', toml_text)
        self.assertIn("mean_read_length = 7556", toml_text)

        if tomllib is not None:
            parsed = tomllib.loads(toml_text)
            self.assertEqual(parsed["pore_type"], "R10")
            self.assertEqual(parsed["nucleotide_type"], "DNA")
            self.assertEqual(parsed["sample_rate"], 5000)
            self.assertEqual(parsed["global_mean_read_length"], 10_000)
            self.assertEqual(parsed["target_yield"], 400_000_000)
            self.assertEqual(parsed["parameters"]["position"], "MS00001")
            self.assertEqual(len(parsed["sample"]), 3)
            by_name = {s["name"]: s for s in parsed["sample"]}
            noro = by_name["NC_039477.1_Norovirus_GII"]
            self.assertEqual(noro["mean_read_length"], 7556)
            self.assertEqual(noro["weight"], 10)
            self.assertIsInstance(noro["weight"], int)

    def test_top_n_preserves_spike_in_and_target_pathogen_roles(self) -> None:
        rows = make_plan_rows()
        selected = select_active_rows(rows, top_n=1)
        taxids = [r["taxid"] for r in selected]
        self.assertEqual(taxids, [562, 122929])
        weights = compute_integer_weights(selected, weight_scale=100_000)
        self.assertGreaterEqual(weights[1], 1)

    def test_rejects_r10_with_native_rna(self) -> None:
        with self.assertRaises(ValueError):
            render_icarust_toml(
                make_plan_rows(),
                output_path=Path("out"),
                sample_name="bad_rna",
                pore_type="R10",
                nucleotide_type="RNA",
            )

    def test_check_genomes_raises_for_missing_fasta(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            with self.assertRaises(FileNotFoundError):
                render_icarust_toml(
                    make_plan_rows(),
                    output_path=Path(tmpdir) / "out",
                    sample_name="missing_fa",
                    genomes_dir=Path(tmpdir),
                    check_genomes=True,
                )

    def test_cli_icarust_converts_plan_tsv_end_to_end(self) -> None:
        runner = CliRunner()
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            genomes_dir = tmp / "genomes"
            genomes_dir.mkdir()
            for row in make_plan_rows():
                (genomes_dir / Path(row["fasta_path"]).name).write_text(">c1\nACGT\n", encoding="utf-8")

            plan_tsv = tmp / "simulation_plan.tsv"
            write_plan_tsv(make_plan_rows(), plan_tsv)
            out_dir = tmp / "icarust_run"

            result = runner.invoke(
                app,
                [
                    "icarust",
                    "--plan",
                    str(plan_tsv),
                    "--out-dir",
                    str(out_dir),
                    "--genomes-dir",
                    str(genomes_dir),
                    "--resolve-paths",
                    "--check-genomes",
                    "--position",
                    "MN_TEST_1",
                ],
            )
            self.assertEqual(result.exit_code, 0, result.stdout)
            profile = out_dir / "icarust_profile.toml"
            script = out_dir / "run_icarust.sh"
            self.assertTrue(profile.exists())
            self.assertTrue(script.exists())

            script_text = script.read_text(encoding="utf-8")
            self.assertIn("icarust -s", script_text)
            self.assertIn("--device MN_TEST_1", script_text)
            self.assertIn("NC_039477.1 (Norovirus GII", script_text)

            loaded = load_simulation_plan(plan_tsv)
            self.assertEqual(len(loaded), 4)

    def test_plan_command_supports_icarust_backend(self) -> None:
        runner = CliRunner()
        recipe = BiomeRecipe.model_validate(
            {
                "metadata": {"name": "adaptive_demo"},
                "biome": {"label": "Demo biome"},
                "kingdom_fractions": {"bacteria": 0.99, "viruses": 0.01},
                "taxa": [
                    {
                        "name": "Escherichia coli",
                        "taxid": 562,
                        "kingdom": "bacteria",
                        "nucleic_acid": "dsDNA",
                        "relative_abundance": 0.99,
                    },
                    {
                        "name": "Human adenovirus 41",
                        "taxid": 10524,
                        "kingdom": "viruses",
                        "nucleic_acid": "dsDNA",
                        "relative_abundance": 0.01,
                        "role": "target_pathogen",
                    },
                ],
                "library_prep": {
                    "molecule_target": "dna",
                    "fragmentation": {"mean_bp": 4000, "sd_bp": 1000, "min_bp": 200},
                },
                "simulation": {
                    "platform": "ont_dna",
                    "backend": "icarust",
                    "total_reads": 1000,
                    "seed": 7,
                },
            }
        )
        lock = {
            "taxa": [
                {
                    "taxid": 562,
                    "accession": "GCF_000005845.2",
                    "genome_length_bp": 4_600_000,
                    "status": "ready",
                    "fasta_path": "genomes/GCF_000005845.2.fna",
                },
                {
                    "taxid": 10524,
                    "accession": "NC_001454.1",
                    "genome_length_bp": 34_188,
                    "status": "ready",
                    "fasta_path": "genomes/NC_001454.1.fna",
                },
            ]
        }

        plan_rows = compute_simulation_plan(recipe, lock, backend="icarust")
        self.assertEqual(len(plan_rows), 2)

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            recipe_path = tmp / "recipe.yaml"
            lock_path = tmp / "recipe.lock.json"
            out_dir = tmp / "sim_icarust"

            import yaml

            recipe_path.write_text(
                yaml.safe_dump(recipe.model_dump(exclude_none=True), sort_keys=False),
                encoding="utf-8",
            )
            lock_path.write_text(json.dumps(lock), encoding="utf-8")

            res = runner.invoke(
                app,
                [
                    "plan",
                    "--recipe",
                    str(recipe_path),
                    "--lock",
                    str(lock_path),
                    "--backend",
                    "icarust",
                    "--out-dir",
                    str(out_dir),
                ],
            )
            self.assertEqual(res.exit_code, 0, res.stdout)
            self.assertTrue((out_dir / "simulation_plan.tsv").exists())
            self.assertTrue((out_dir / "icarust_profile.toml").exists())
            self.assertTrue((out_dir / "run_icarust.sh").exists())

            script = render_icarust_script(
                out_dir / "icarust_profile.toml",
                selected_rows=plan_rows,
            )
            self.assertIn("NC_001454.1", script)


if __name__ == "__main__":
    unittest.main()
