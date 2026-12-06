"""Offline unit tests for MGnify v2 DNA/RNA study and ENA run discovery."""

from pathlib import Path
import tempfile
import unittest

import httpx

from biomesmith.drafter.mgnify import (
    fetch_ena_runs_for_study,
    fetch_filtered_studies,
    fetch_sra_runs_by_keyword,
    resolve_biome_lineage,
    write_studies_tsv,
)


class TestMGnifyExplorer(unittest.TestCase):
    def test_resolve_biome_lineage_preset_and_explicit(self) -> None:
        self.assertEqual(resolve_biome_lineage("wastewater"), "root:Engineered:Wastewater")
        with self.assertRaises(ValueError):
            resolve_biome_lineage("unknown_planet")

    def test_filters_strictly_by_dna_or_rna_and_excludes_amplicon(self) -> None:
        studies_payload = {
            "count": 3,
            "items": [
                {
                    "accession": "MGYS1",
                    "title": "Wastewater DNA shotgun",
                    "ena_accessions": ["PRJEB1"],
                    "biome": {"lineage": "root:Engineered:Wastewater"},
                },
                {
                    "accession": "MGYS2",
                    "title": "Wastewater RNA metatranscriptome",
                    "ena_accessions": ["PRJEB2"],
                    "biome": {"lineage": "root:Engineered:Wastewater"},
                },
                {
                    "accession": "MGYS3",
                    "title": "Wastewater 16S",
                    "ena_accessions": ["PRJEB3"],
                    "biome": {"lineage": "root:Engineered:Wastewater"},
                },
            ],
        }
        analyses = {
            "MGYS1": {"items": [{"experiment_type": "Metagenomic"}]},
            "MGYS2": {"items": [{"experiment_type": "Metatranscriptomic"}]},
            "MGYS3": {"items": [{"experiment_type": "Amplicon"}]},
        }

        def mock_handler(request: httpx.Request) -> httpx.Response:
            if request.url.path.endswith("/studies/"):
                return httpx.Response(200, json=studies_payload)
            for acc, payload in analyses.items():
                if f"/studies/{acc}/analyses/" in request.url.path:
                    return httpx.Response(200, json=payload)
            return httpx.Response(404)

        with httpx.Client(transport=httpx.MockTransport(mock_handler)) as client:
            _, dna_studies = fetch_filtered_studies(client, "root:Engineered:Wastewater", molecule_type="dna")
            _, rna_studies = fetch_filtered_studies(client, "root:Engineered:Wastewater", molecule_type="rna")

        self.assertEqual([s["accession"] for s in dna_studies], ["MGYS1"])
        self.assertEqual([s["accession"] for s in rna_studies], ["MGYS2"])

    def test_fetch_ena_runs_filters_amplicon_and_shallow_runs(self) -> None:
        ena_tsv = (
            "run_accession\tlibrary_source\tlibrary_strategy\tinstrument_platform\tread_count\n"
            "ERR1\tMETAGENOMIC\tWGS\tILLUMINA\t1500000\n"
            "ERR2\tMETAGENOMIC\tAMPLICON\tILLUMINA\t900000\n"
            "ERR3\tMETAGENOMIC\tWGS\tILLUMINA\t5000\n"
        )

        def mock_handler(request: httpx.Request) -> httpx.Response:
            return httpx.Response(200, text=ena_tsv)

        study = {
            "accession": "MGYS1",
            "ena_accessions": ["PRJEB1"],
            "biome": {"lineage": "root:Engineered:Wastewater"},
        }
        with httpx.Client(transport=httpx.MockTransport(mock_handler)) as client:
            runs = fetch_ena_runs_for_study(client, study, molecule_type="dna", min_reads=250_000)

        self.assertEqual([r["run_accession"] for r in runs], ["ERR1"])
        self.assertEqual(runs[0]["read_count"], "1500000")

    def test_write_studies_tsv(self) -> None:
        study = {
            "accession": "MGYS1",
            "ena_accessions": ["PRJEB1"],
            "molecule_type": "dna",
            "experiment_types": ["metagenomic"],
            "biome": {"lineage": "root:Engineered:Wastewater"},
            "updated_at": "2026-10-30",
            "title": "Clean\ttitle\nline",
        }
        with tempfile.TemporaryDirectory() as tmpdir:
            out = Path(tmpdir) / "studies.tsv"
            write_studies_tsv([study], out)
            lines = out.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(lines), 2)
            self.assertIn("Clean title line", lines[1])


    def test_fetch_sra_runs_by_keyword_filters_shallow_runs(self) -> None:
        esearch_json = {"esearchresult": {"count": "2", "idlist": ["101", "102"]}}
        esummary_json = {
            "result": {
                "101": {
                    "expxml": '<Study acc="ERP192506"/><Bioproject>PRJEB999</Bioproject><Platform>ILLUMINA</Platform>',
                    "runs": '<Run acc="ERR17219036" total_spots="6787764"/>',
                },
                "102": {
                    "expxml": '<Study acc="ERP192506"/><Bioproject>PRJEB999</Bioproject><Platform>ILLUMINA</Platform>',
                    "runs": '<Run acc="ERR17219037" total_spots="1000"/>',
                },
            }
        }

        def mock_handler(request: httpx.Request) -> httpx.Response:
            if "esearch.fcgi" in str(request.url):
                return httpx.Response(200, json=esearch_json)
            if "esummary.fcgi" in str(request.url):
                return httpx.Response(200, json=esummary_json)
            return httpx.Response(404)

        with httpx.Client(transport=httpx.MockTransport(mock_handler)) as client:
            total, runs = fetch_sra_runs_by_keyword(
                client,
                search_phrase="milk kefir",
                molecule_type="dna",
                biome_label="milk_kefir",
                min_reads=250_000,
                request_delay=0.0,
            )

        self.assertEqual(total, 2)
        self.assertEqual([r["run_accession"] for r in runs], ["ERR17219036"])
        self.assertEqual(runs[0]["study_accession"], "ERP192506")

    def test_fetch_sra_runs_retries_after_429(self) -> None:
        attempts = {"esummary": 0}
        esearch_json = {"esearchresult": {"count": "1", "idlist": ["101"]}}
        esummary_json = {
            "result": {
                "101": {
                    "expxml": '<Study acc="SRP465618"/><Bioproject>PRJNA1</Bioproject><Platform>ILLUMINA</Platform>',
                    "runs": '<Run acc="SRR26348135" total_spots="3000000"/>',
                }
            }
        }

        def mock_handler(request: httpx.Request) -> httpx.Response:
            if "esearch.fcgi" in str(request.url):
                return httpx.Response(200, json=esearch_json)
            if "esummary.fcgi" in str(request.url):
                attempts["esummary"] += 1
                if attempts["esummary"] == 1:
                    return httpx.Response(429, headers={"Retry-After": "0"})
                return httpx.Response(200, json=esummary_json)
            return httpx.Response(404)

        with httpx.Client(transport=httpx.MockTransport(mock_handler)) as client:
            total, runs = fetch_sra_runs_by_keyword(
                client,
                search_phrase="water kefir",
                molecule_type="dna",
                biome_label="water_kefir",
                min_reads=250_000,
                request_delay=0.0,
            )

        self.assertEqual(attempts["esummary"], 2)
        self.assertEqual(total, 1)
        self.assertEqual([r["run_accession"] for r in runs], ["SRR26348135"])


if __name__ == "__main__":
    unittest.main()
