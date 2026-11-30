"""Download every input of Experiments A and B into data/raw/.

All URLs come from configs/datasets.yaml. Files that already exist are kept.

Known limitation: the three original human cohorts use NCBI-generated count
tables (https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts). In
2026 that service sometimes answers scripts with a reCAPTCHA page; when that
happens this script prints the exact URL to open in a browser and the file
name to save it under, and continues with the other files.

Run from the repository root:
    python scripts/download_data.py            # Experiments A and B
    python scripts/download_data.py --all      # also the exploratory inputs listed in the registry
"""

from __future__ import annotations

import argparse
import csv
import io
import urllib.request
from pathlib import Path

from transcomp_r.data.geo import ManualDownloadRequired, fetch_ncbi_counts, ncbi_counts_url
from transcomp_r.data.registry import load_registry, published_artifacts
from transcomp_r.utils.paths import RAW_DIR

USER_AGENT = {"User-Agent": "transcomp-r-sarcopenia (research reproducibility)"}


def download(url: str, destination: Path) -> None:
    """Fetch `url` into `destination` unless the file already exists."""
    if destination.exists():
        print(f"  [exists]     {destination.relative_to(RAW_DIR)}")
        return
    destination.parent.mkdir(parents=True, exist_ok=True)
    request = urllib.request.Request(url, headers=USER_AGENT)
    with urllib.request.urlopen(request, timeout=300) as response:
        destination.write_bytes(response.read())
    print(f"  [downloaded] {destination.relative_to(RAW_DIR)} ({destination.stat().st_size:,} bytes)")


def download_gene_annotation(url: str, destination: Path) -> None:
    """Fetch the authors' GeneAnnotation.csv and keep only GeneID and Symbol."""
    if destination.exists():
        print(f"  [exists]     {destination.relative_to(RAW_DIR)}")
        return
    request = urllib.request.Request(url, headers=USER_AGENT)
    with urllib.request.urlopen(request, timeout=300) as response:
        reader = csv.reader(io.TextIOWrapper(io.BytesIO(response.read()), encoding="utf-8-sig"))
    header = next(reader)
    gene_id, symbol = header.index("GeneID"), header.index("Symbol")
    with open(destination, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["GeneID", "Symbol"])
        for row in reader:
            writer.writerow([row[gene_id], row[symbol]])
    print(f"  [downloaded] {destination.relative_to(RAW_DIR)} (GeneID and Symbol columns only)")


def main() -> None:
    """Download the published artifacts and each registry dataset's files (Experiments A and B; all with --all).

    NCBI count tables that return a verification page are collected and printed at the end as manual downloads.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--all", action="store_true", help="also download exploratory datasets")
    args = parser.parse_args()
    experiments = {"A", "B"} | ({"exploratory"} if args.all else set())

    print("Published artifacts")
    for name, artifact in published_artifacts().items():
        destination = RAW_DIR / artifact["file"]
        if name == "gene_annotation":
            download_gene_annotation(artifact["url"], destination)
        else:
            download(artifact["url"], destination)

    manual: list[str] = []
    for record in load_registry().values():
        if not experiments & set(record.experiment):
            continue
        print(f"\n{record.dataset_id} ({record.role})")
        for item in record.downloads:
            download(item["url"], RAW_DIR / item["path"])
        if record.ncbi_counts_filename:
            destination = record.path("counts")
            if destination.exists():
                print(f"  [exists]     {destination.relative_to(RAW_DIR)}")
                continue
            try:
                fetch_ncbi_counts(record.accession, record.ncbi_counts_filename, destination)
                print(f"  [downloaded] {destination.relative_to(RAW_DIR)}")
            except ManualDownloadRequired:
                manual.append(f"{ncbi_counts_url(record.accession, record.ncbi_counts_filename)}\n"
                              f"    -> save as {destination}")

    if manual:
        print("\nMANUAL DOWNLOAD REQUIRED (NCBI returned a verification page):")
        print("Open each URL in a web browser and save the file under the given name.")
        for item in manual:
            print(f"  {item}")
    else:
        print("\nAll inputs are present in data/raw/.")


if __name__ == "__main__":
    main()
