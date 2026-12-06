"""Offline unit tests for stratified random SRA block subsampling."""

from pathlib import Path
import tempfile
import unittest

from biomesmith.drafter.subsample_sra import (
    plan_stratified_blocks,
    read_run_manifest,
    render_bash_script,
)


class TestStratifiedSubsampler(unittest.TestCase):
    def test_plan_blocks_non_overlapping_within_bounds_and_deterministic(self) -> None:
        b1 = plan_stratified_blocks(total_spots=5_000_000, target_reads=250_000, num_blocks=10, seed=42)
        b2 = plan_stratified_blocks(total_spots=5_000_000, target_reads=250_000, num_blocks=10, seed=42)
        self.assertEqual(b1, b2)
        self.assertEqual(len(b1), 10)
        total_selected = sum(end - start + 1 for start, end in b1)
        self.assertEqual(total_selected, 250_000)
        # Strictly increasing, non-overlapping, and inside [1, total_spots]
        for idx, (start, end) in enumerate(b1):
            self.assertGreaterEqual(start, 1)
            self.assertLessEqual(end, 5_000_000)
            if idx > 0:
                self.assertGreater(start, b1[idx - 1][1])

    def test_short_run_returns_full_range_without_oversampling(self) -> None:
        self.assertEqual(plan_stratified_blocks(total_spots=100_000, target_reads=250_000), [(1, 100_000)])

    def test_round_robin_prefers_distinct_studies(self) -> None:
        tsv = (
            "study_accession\trun_accession\tread_count\n"
            "S1\tERR1\t1000000\n"
            "S1\tERR2\t1000000\n"
            "S2\tERR3\t1000000\n"
            "S3\tERR4\t1000000\n"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            p = Path(tmpdir) / "runs.tsv"
            p.write_text(tsv, encoding="utf-8")
            picked = read_run_manifest(p, max_runs=3)
        self.assertEqual([r["run_accession"] for r in picked], ["ERR1", "ERR3", "ERR4"])

    def test_render_bash_script_contains_fastq_dump_slices(self) -> None:
        runs = [{"study_accession": "MGYS1", "run_accession": "ERR1101751", "read_count": "3001431"}]
        script = render_bash_script(runs, reads_per_run=250_000, num_blocks=10, seed=42, out_dir="out")
        self.assertIn("set -euo pipefail", script)
        self.assertEqual(script.count("fastq-dump --split-3"), 10)
        self.assertIn('compgen -G "$TMP_DIR/b*/ERR1101751_1.fastq"', script)


if __name__ == "__main__":
    unittest.main()
