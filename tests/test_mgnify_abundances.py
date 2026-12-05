"""Offline unit tests for MGnify taxonomic abundance fetching and tidying."""

from pathlib import Path
import tempfile
import unittest

from biomesmith.drafter.mgnify_abundances import (
    iter_tidy_abundance_rows,
    select_taxonomy_download,
)


class TestMGnifyAbundances(unittest.TestCase):
    def test_select_taxonomy_download_prefers_newest_full_resolution(self) -> None:
        downloads = [
            {
                "download_type": "Taxonomic analysis",
                "alias": "phylum_taxonomy_abundances_v5.0.tsv",
                "url": "https://ftp.ebi.ac.uk/phylum_taxonomy_abundances_v5.0.tsv",
            },
            {
                "download_type": "Taxonomic analysis",
                "alias": "taxonomy_abundances_v3.0.tsv",
                "url": "https://ftp.ebi.ac.uk/taxonomy_abundances_v3.0.tsv",
            },
            {
                "download_type": "Taxonomic analysis",
                "alias": "ERP1_taxonomy_abundances_SSU_v5.0.tsv",
                "url": "https://ftp.ebi.ac.uk/ERP1_taxonomy_abundances_SSU_v5.0.tsv",
            },
            {
                "download_type": "Taxonomic analysis",
                "alias": "ERP1_taxonomy_abundances_LSU_v5.0.tsv",
                "url": "https://ftp.ebi.ac.uk/ERP1_taxonomy_abundances_LSU_v5.0.tsv",
            },
        ]
        chosen = select_taxonomy_download(downloads)
        self.assertIsNotNone(chosen)
        self.assertEqual(chosen["alias"], "ERP1_taxonomy_abundances_SSU_v5.0.tsv")

    def test_iter_tidy_abundance_rows_computes_relative_abundances(self) -> None:
        matrix_text = (
            "#SampleID\tERR1\tERR2\n"
            "Root;k__Bacteria;p__Proteobacteria\t75\t0\n"
            "Root;k__Bacteria;p__Bacteroidetes\t25\t50\n"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            matrix_path = Path(tmpdir) / "tax.tsv"
            matrix_path.write_text(matrix_text, encoding="utf-8")
            rows = list(
                iter_tidy_abundance_rows(
                    matrix_path, "MGYS00000001", "metagenomic", "taxonomy_abundances_v5.0.tsv"
                )
            )

        self.assertEqual(len(rows), 3)  # zero-count cell omitted
        by_key = {(r["sample_run"], r["taxonomy"]): float(r["relative_abundance"]) for r in rows}
        self.assertAlmostEqual(by_key[("ERR1", "Root;k__Bacteria;p__Proteobacteria")], 0.75)
        self.assertAlmostEqual(by_key[("ERR1", "Root;k__Bacteria;p__Bacteroidetes")], 0.25)
        self.assertAlmostEqual(by_key[("ERR2", "Root;k__Bacteria;p__Bacteroidetes")], 1.0)


if __name__ == "__main__":
    unittest.main()
