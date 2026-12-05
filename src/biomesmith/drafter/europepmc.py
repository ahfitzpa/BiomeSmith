"""Europe PMC open-access search and JATS full-text XML retrieval client."""

from __future__ import annotations

from dataclasses import dataclass
import httpx

EUROPEPMC_SEARCH_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EUROPEPMC_FULLTEXT_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"


@dataclass
class LiteratureHit:
    pmcid: str
    pmid: str | None
    title: str
    pub_year: str | None
    journal: str | None


def search_open_access(query: str, page_size: int = 10, timeout: float = 20.0) -> list[LiteratureHit]:
    """Search Europe PMC for Open-Access articles with full-text XML available."""
    oa_query = f"({query}) AND OPEN_ACCESS:y"
    params = {
        "query": oa_query,
        "format": "json",
        "resultType": "core",
        "pageSize": page_size,
    }
    with httpx.Client(timeout=timeout) as client:
        resp = client.get(EUROPEPMC_SEARCH_URL, params=params)
        resp.raise_for_status()
        payload = resp.json()

    hits: list[LiteratureHit] = []
    for item in payload.get("resultList", {}).get("result", []):
        pmcid = item.get("pmcid")
        if not pmcid:
            continue
        hits.append(
            LiteratureHit(
                pmcid=pmcid,
                pmid=item.get("pmid"),
                title=item.get("title", ""),
                pub_year=item.get("pubYear"),
                journal=item.get("journalTitle"),
            )
        )
    return hits


def fetch_fulltext_xml(pmcid: str, timeout: float = 30.0) -> str:
    """Download Open-Access JATS XML for a given PMCID."""
    url = EUROPEPMC_FULLTEXT_URL.format(pmcid=pmcid)
    with httpx.Client(timeout=timeout) as client:
        resp = client.get(url)
        resp.raise_for_status()
        return resp.text
