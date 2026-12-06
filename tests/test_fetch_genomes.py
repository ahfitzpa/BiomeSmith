"""Offline unit tests for NCBI genome resolution, FASTA metrics and lockfile creation."""

import io
from pathlib import Path
import tempfile
import unittest
import zipfile

import httpx

from biomesmith.engine.fetch_genomes import (
    build_lockfile,
    compute_fasta_stats,
    parse_local_overrides,
)
from biomesmith.schema import BiomeRecipe


def make_zip_with_fna(acc: str, seq_text: str) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        zf.writestr(f"ncbi_dataset/data/{acc}/{acc}_genomic.fna", seq_text)
    return buf.getvalue()


class TestFetchGenomes(unittest.TestCase):
    def test_compute_fasta_stats_streams_accurately(self) -> None:
        fasta = ">contig1\nGGCCAA\n>contig2\nTTGG\n"
        with tempfile.TemporaryDirectory() as tmpdir:
            p = Path(tmpdir) / "test.fna"
            p.write_text(fasta, encoding="utf-8")
            stats = compute_fasta_stats(p)
        self.assertEqual(stats["genome_length_bp"], 10)
        self.assertEqual(stats["contig_count"], 2)
        self.assertAlmostEqual(stats["gc_fraction"], 0.6)
        self.assertEqual(len(stats["sha256"]), 64)

    def test_build_lockfile_downloads_cellular_viral_and_override(self) -> None:
        recipe = BiomeRecipe.model_validate(
            {
                "metadata": {"name": "mini_test"},
                "biome": {"label": "Mini test biome"},
                "kingdom_fractions": {"bacteria": 0.5, "viruses": 0.2, "host_or_eukaryote": 0.3},
                "taxa": [
                    {
                        "name": "Escherichia coli",
                        "taxid": 562,
                        "kingdom": "bacteria",
                        "relative_abundance": 0.5,
                    },
                    {
                        "name": "Norovirus GII",
                        "taxid": 122929,
                        "kingdom": "viruses",
                        "nucleic_acid": "ssRNA+",
                        "relative_abundance": 0.2,
                        "genome_policy": "specific_accession",
                        "accessions": ["NC_039477.1"],
                    },
                    {
                        "name": "Homo sapiens",
                        "taxid": 9606,
                        "kingdom": "host_or_eukaryote",
                        "relative_abundance": 0.3,
                    },
                ],
            }
        )

        ecoli_zip = make_zip_with_fna("GCF_000005845.2", ">chr\nACGTACGT\n")

        def mock_handler(request: httpx.Request) -> httpx.Response:
            url = str(request.url)
            if "/genome/taxon/562/dataset_report" in url:
                return httpx.Response(
                    200,
                    json={
                        "reports": [
                            {
                                "accession": "GCF_000005845.2",
                                "assembly_stats": {"total_sequence_length": "8"},
                            }
                        ]
                    },
                )
            if "/genome/accession/GCF_000005845.2/download" in url:
                return httpx.Response(200, content=ecoli_zip)
            if "efetch.fcgi" in url and "NC_039477.1" in url:
                return httpx.Response(200, text=">NC_039477.1\nGGGGCCCC\n")
            return httpx.Response(404)

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            host_fa = tmp / "GRCh38_mini.fa"
            host_fa.write_text(">chr1\nAAAATTTT\n", encoding="utf-8")
            overrides = parse_local_overrides([f"9606={host_fa}"])

            with httpx.Client(transport=httpx.MockTransport(mock_handler)) as client:
                lock = build_lockfile(
                    recipe,
                    genomes_dir=tmp / "genomes",
                    local_overrides=overrides,
                    client=client,
                    request_delay=0.0,
                )

        by_taxid = {t["taxid"]: t for t in lock["taxa"]}
        self.assertEqual(by_taxid[562]["accession"], "GCF_000005845.2")
        self.assertEqual(by_taxid[562]["genome_length_bp"], 8)
        self.assertEqual(by_taxid[122929]["accession"], "NC_039477.1")
        self.assertAlmostEqual(by_taxid[122929]["gc_fraction"], 1.0)
        self.assertEqual(by_taxid[9606]["source"], "local_override")
        self.assertEqual(by_taxid[9606]["genome_length_bp"], 8)

    def test_build_lockfile_retries_after_ncbi_429(self) -> None:
        recipe = BiomeRecipe.model_validate(
            {
                "metadata": {"name": "retry_test"},
                "biome": {"label": "Retry biome"},
                "kingdom_fractions": {"bacteria": 1.0},
                "taxa": [
                    {"name": "Escherichia coli", "taxid": 562, "kingdom": "bacteria", "relative_abundance": 1.0}
                ],
            }
        )
        attempts = {"count": 0}

        def mock_handler(request: httpx.Request) -> httpx.Response:
            attempts["count"] += 1
            if attempts["count"] == 1:
                return httpx.Response(429, headers={"Retry-After": "0"})
            return httpx.Response(
                200,
                json={"reports": [{"accession": "GCF_000005845.2", "assembly_stats": {"total_sequence_length": "8"}}]},
            )

        with tempfile.TemporaryDirectory() as tmpdir:
            with httpx.Client(transport=httpx.MockTransport(mock_handler)) as client:
                lock = build_lockfile(
                    recipe,
                    genomes_dir=Path(tmpdir) / "genomes",
                    resolve_only=True,
                    client=client,
                    request_delay=0.0,
                )

        self.assertEqual(attempts["count"], 2)
        self.assertEqual(lock["taxa"][0]["accession"], "GCF_000005845.2")


if __name__ == "__main__":
    unittest.main()
