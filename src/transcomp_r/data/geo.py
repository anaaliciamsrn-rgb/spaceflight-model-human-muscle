"""Readers for GEO files: NCBI-generated count tables and series matrices.

The authors' R code downloads human counts from the NCBI "rnaseq_counts"
service (https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts).
Since 2026 that endpoint can answer automated requests with a reCAPTCHA page
instead of the file, so the pipeline reads a local copy and only *attempts*
the download, failing with instructions for a manual browser download.
"""

from __future__ import annotations

import gzip
import io
import urllib.request
from pathlib import Path

import pandas as pd

NCBI_COUNTS_URL = (
    "https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts"
    "&acc={accession}&file={filename}"
)
USER_AGENT = {"User-Agent": "transcomp-r-sarcopenia (research reproducibility)"}


class ManualDownloadRequired(RuntimeError):
    """Raised when a file cannot be fetched automatically."""


def ncbi_counts_url(accession: str, filename: str) -> str:
    """URL of an NCBI-generated raw count table for a GEO series."""
    return NCBI_COUNTS_URL.format(accession=accession, filename=filename)


def fetch_ncbi_counts(accession: str, filename: str, destination: Path) -> Path:
    """Download an NCBI-generated count table to `destination` (gzip TSV).

    Raises ManualDownloadRequired if NCBI returns an HTML page (for example a
    reCAPTCHA challenge) instead of gzip data.
    """
    url = ncbi_counts_url(accession, filename)
    request = urllib.request.Request(url, headers=USER_AGENT)
    with urllib.request.urlopen(request, timeout=120) as response:
        payload = response.read()
    if not payload.startswith(b"\x1f\x8b"):
        raise ManualDownloadRequired(
            f"NCBI did not return a gzip file for {accession}. Download it in a browser:\n"
            f"  {url}\nand save it as {destination}"
        )
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_bytes(payload)
    return destination


def read_ncbi_counts(path: Path) -> pd.DataFrame:
    """Read an NCBI raw-count table: genes (Entrez GeneID, str) x samples (GSM)."""
    with gzip.open(path, "rb") as handle:
        table = pd.read_csv(io.BytesIO(handle.read()), sep="\t", index_col=0, dtype={0: str})
    table.index = table.index.astype(str)
    return table


def read_series_matrix_characteristics(path: Path) -> pd.DataFrame:
    """Sample metadata from a GEO series matrix.

    Returns one row per sample with columns `gsm`, `title` and one column per
    "key: value" characteristic. Characteristics are parsed by key rather than
    by position because GEO shifts the position of a key when a sample lacks
    an earlier value.
    """
    titles: list[str] = []
    accessions: list[str] = []
    characteristics: dict[str, dict[int, str]] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = [value.strip('"') for value in line.rstrip("\n").split("\t")]
            if fields[0] == "!Sample_title":
                titles = fields[1:]
            elif fields[0] == "!Sample_geo_accession":
                accessions = fields[1:]
            elif fields[0] == "!Sample_characteristics_ch1":
                for index, value in enumerate(fields[1:]):
                    if ": " in value:
                        key, item = value.split(": ", 1)
                        characteristics.setdefault(key.strip(), {})[index] = item.strip()
    table = pd.DataFrame(characteristics, index=range(len(accessions)))
    table.insert(0, "title", titles)
    table.insert(0, "gsm", accessions)
    return table
