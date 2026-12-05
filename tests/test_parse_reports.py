"""Offline unit tests for Kraken2, MMseqs2 and Bracken report parsing."""

from pathlib import Path
import tempfile
import unittest

from biomesmith.drafter.parse_reports import parse_report, write_tidy_report

SAMPLE_KRAKEN_REPORT = """\
10.00\t100\t100\tU\t0\tunclassified
90.00\t900\t0\tR\t1\troot
80.00\t800\t0\tR1\t131567\t  cellular organisms
60.00\t600\t0\tD\t2\t    Bacteria
60.00\t600\t600\tS\t562\t      Escherichia coli
20.00\t200\t0\tD\t2759\t    Eukaryota
12.00\t120\t0\tK\t4751\t      Fungi
12.00\t120\t120\tS\t4932\t        Saccharomyces cerevisiae
8.00\t80\t80\tS\t9606\t      Homo sapiens
10.00\t100\t0\tD\t10239\t    Viruses
10.00\t100\t100\tS\t122929\t      Norovirus GII
"""

SAMPLE_BRACKEN_TSV = """\
name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads
Escherichia coli\t562\tS\t500\t100\t600\t0.75000
Norovirus GII\t122929\tS\t200\t0\t200\t0.25000
"""


class TestReportParser(unittest.TestCase):
    def test_parses_multikingdom_kraken_or_mmseqs_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            report_path = Path(tmpdir) / "sample.kreport"
            report_path.write_text(SAMPLE_KRAKEN_REPORT, encoding="utf-8")

            rows = parse_report(report_path, sample_id="ERR1", molecule_type="rna", target_rank="S")

        by_taxid = {r["taxid"]: r for r in rows}
        self.assertEqual(set(by_taxid), {"562", "4932", "9606", "122929"})
        self.assertEqual(by_taxid["562"]["kingdom"], "bacteria")
        self.assertEqual(by_taxid["4932"]["kingdom"], "fungi")
        self.assertEqual(by_taxid["9606"]["kingdom"], "eukaryota")
        self.assertEqual(by_taxid["122929"]["kingdom"], "viruses")
        # Denominator = 900 root + 100 unclassified = 1000 total reads
        self.assertAlmostEqual(float(by_taxid["122929"]["relative_abundance"]), 0.10)

    def test_parses_bracken_table_and_writes_tsv(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            bracken_path = Path(tmpdir) / "sample.bracken"
            out_path = Path(tmpdir) / "tidy.tsv"
            bracken_path.write_text(SAMPLE_BRACKEN_TSV, encoding="utf-8")

            rows = parse_report(bracken_path, sample_id="ERR2", molecule_type="dna")
            write_tidy_report(rows, out_path)
            lines = out_path.read_text(encoding="utf-8").splitlines()

        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[0]["classifier"], "bracken")
        self.assertEqual(len(lines), 3)

    def test_rejects_invalid_molecule_type(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            p = Path(tmpdir) / "empty.kreport"
            p.write_text(SAMPLE_KRAKEN_REPORT, encoding="utf-8")
            with self.assertRaises(ValueError):
                parse_report(p, sample_id="ERR1", molecule_type="16s")


if __name__ == "__main__":
    unittest.main()
