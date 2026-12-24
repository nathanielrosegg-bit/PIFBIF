"""NCBI E-utilities client: PubMed metadata + best-effort CDS lookup.

Rate limit: 3 requests/second without an API key -> 0.35 s minimum interval.
Used by the UniProt plugin for (a) literature reference metadata and
(b) best-effort CDS retrieval (gene + organism RefSeq mRNA -> GenBank CDS).
"""

from __future__ import annotations

import re
import time
import xml.etree.ElementTree as ET
from typing import Any

import requests

from pifbif.config import Config
from pifbif.http import HttpError

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
MIN_INTERVAL = 0.35  # 3 req/s without API key


class NcbiClient:
    """Thin wrapper over esearch/efetch with throttling and retries."""

    def __init__(self, config: Config, session: requests.Session | None = None):
        self.config = config
        self.http_cfg = config.http
        self.session = session or requests.Session()
        self.session.headers["User-Agent"] = self.http_cfg.user_agent
        self._last = 0.0

    # -- low level -----------------------------------------------------------

    def _throttle(self) -> None:
        wait = MIN_INTERVAL - (time.monotonic() - self._last)
        if wait > 0:
            time.sleep(wait)

    def _get(self, path: str, params: dict[str, Any]) -> str:
        url = f"{EUTILS_BASE}/{path}"
        last_error: Exception | None = None
        for attempt in range(self.http_cfg.retries + 1):
            self._throttle()
            try:
                resp = self.session.get(url, params=params, timeout=self.http_cfg.timeout)
                self._last = time.monotonic()
                if resp.status_code == 429 or resp.status_code >= 500:
                    last_error = HttpError(url, resp.status_code, resp.text[:200])
                    time.sleep(self.http_cfg.retry_backoff * (attempt + 1))
                    continue
                resp.raise_for_status()
                return resp.text
            except requests.RequestException as exc:
                last_error = exc
                time.sleep(self.http_cfg.retry_backoff * (attempt + 1))
        raise HttpError(url, None, str(last_error))

    # -- esearch / efetch ------------------------------------------------------

    def esearch(self, db: str, term: str, retmax: int = 5) -> list[str]:
        text = self._get(
            "esearch.fcgi",
            {"db": db, "term": term, "retmode": "json", "retmax": retmax},
        )
        import json

        data = json.loads(text)
        return list(data.get("esearchresult", {}).get("idlist", []))

    def efetch(self, db: str, ids: str, rettype: str = "gb", retmode: str = "text") -> str:
        return self._get(
            "efetch.fcgi",
            {"db": db, "id": ids, "rettype": rettype, "retmode": retmode},
        )

    def esummary(self, db: str, ids: str) -> dict[str, Any]:
        """esummary.fcgi -> the ``result`` mapping (uids + per-uid records)."""
        import json

        text = self._get(
            "esummary.fcgi",
            {"db": db, "id": ids, "retmode": "json"},
        )
        return json.loads(text).get("result", {})

    # -- PubMed metadata --------------------------------------------------------

    def pubmed_metadata(self, pmids: list[str]) -> list[dict[str, Any]]:
        """Fetch title/authors/year/journal/doi for a list of PMIDs."""
        if not pmids:
            return []
        xml_text = self.efetch("pubmed", ",".join(pmids), rettype="xml")
        refs: list[dict[str, Any]] = []
        try:
            root = ET.fromstring(xml_text)
        except ET.ParseError:
            return []
        for article in root.iter("PubmedArticle"):
            pmid_el = article.findtext(".//PMID")
            title = article.findtext(".//ArticleTitle") or ""
            journal = article.findtext(".//Journal/Title") or ""
            year = None
            pub_date = article.find(".//PubDate")
            if pub_date is not None:
                year = pub_date.findtext("Year") or pub_date.findtext("MedlineDate")
                if year:
                    m = re.search(r"(\d{4})", year)
                    year = int(m.group(1)) if m else None
            authors = []
            for author in article.iter("Author"):
                last = author.findtext("LastName")
                fore = author.findtext("ForeName")
                if last:
                    authors.append(f"{last} {fore}".strip() if fore else last)
            doi = None
            for aid in article.iter("ArticleId"):
                if aid.get("IdType") == "doi":
                    doi = (aid.text or "").strip() or None
                    break
            refs.append(
                {
                    "pmid": pmid_el,
                    "title": title,
                    "authors": authors,
                    "year": year,
                    "journal": journal,
                    "doi": doi,
                }
            )
        return refs

    # -- best-effort CDS ----------------------------------------------------------

    def fetch_cds(
        self, gene: str, organism_name: str, max_candidates: int = 3
    ) -> tuple[str | None, str | None]:
        """Find a RefSeq mRNA for gene+organism and extract its CDS.

        Returns (cds_sequence, source) or (None, None) on any failure.
        """
        term = (
            f'{gene}[Gene] AND {organism_name}[org] '
            f'AND refseq[filter] AND "mRNA"[filter]'
        )
        try:
            uids = self.esearch("nucleotide", term, retmax=max_candidates)
        except HttpError:
            return None, None
        for uid in uids:
            try:
                gb = self.efetch("nucleotide", uid, rettype="gb")
            except HttpError:
                continue
            result = self._parse_cds(gb)
            if result is not None:
                return result
        return None, None

    @staticmethod
    def _parse_cds(gb: str) -> tuple[str, str] | None:
        """Parse a GenBank flat file: return (cds_seq, 'refseq:<accession>')."""
        m = re.search(r"^LOCUS\s+(\S+)", gb, re.MULTILINE)
        if not m:
            return None
        accession = m.group(1)
        # CDS feature: plain range only (skip join/complement for v1).
        cds_m = re.search(r"^\s+CDS\s+(\d+)\.\.(\d+)\s*$", gb, re.MULTILINE)
        if not cds_m:
            return None
        start, end = int(cds_m.group(1)), int(cds_m.group(2))
        # ORIGIN section: sequence lines between ORIGIN and //.
        origin_m = re.search(r"^ORIGIN\s*\n(.*?)\n//", gb, re.DOTALL | re.MULTILINE)
        if not origin_m:
            return None
        seq = re.sub(r"\s+", "", origin_m.group(1)).upper()
        if end > len(seq):
            return None
        return seq[start - 1 : end], f"refseq:{accession}"
