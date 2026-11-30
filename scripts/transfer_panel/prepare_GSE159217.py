"""Prepare GSE159217 for the transfer panel.

Source: GEO GSE159217, "RNAseq of old and young males with equal physical
activity" (Lagerwaard et al. 2021). Human vastus lateralis, bulk RNA-seq,
per-sample count files in GSE159217_RAW.tar, all male.

Inclusion: GEO sample characteristics state "tissue: Vastus Lateralis Muscle"
and "Sex: Male" for every sample.
Contrast (ageing): "age group: Older" (case) vs "age group: Young" (control).

Inputs:  data/raw/GSE159217_RAW.tar, data/raw/GSE159217_series_matrix.txt.gz,
         data/raw/hgnc_complete_set.txt
Outputs: data/raw/transfer_panel/GSE159217/{expression.csv.gz, samples.csv, meta.json}
Run:     python scripts/transfer_panel/prepare_GSE159217.py
"""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import tarfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
OUT = RAW / "transfer_panel" / "GSE159217"


def series_characteristics(path: Path) -> pd.DataFrame:
    """Read gsm, title and 'key: value' sample characteristics (keys lower-cased) from a gzipped series matrix."""
    rows = {}
    titles, gsm = [], []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = [v.strip('"') for v in line.rstrip("\n").split("\t")]
            if fields[0] == "!Sample_title":
                titles = fields[1:]
            elif fields[0] == "!Sample_geo_accession":
                gsm = fields[1:]
            elif fields[0] == "!Sample_characteristics_ch1":
                for i, value in enumerate(fields[1:]):
                    if ": " in value:
                        key, item = value.split(": ", 1)
                        rows.setdefault(key.strip().lower(), {})[i] = item.strip()
    table = pd.DataFrame(rows, index=range(len(gsm)))
    table.insert(0, "title", titles)
    table.insert(0, "gsm", gsm)
    return table


def main() -> None:
    """Build the older (case) vs young (control) men dataset from locally supplied files.

    Reads per-sample count files from the RAW tar (rows whose ID starts with '__' removed), maps Ensembl IDs to
    HGNC symbols (only 1:1 IDs kept, duplicates summed) and writes outputs directly, not via a common module.
    """
    OUT.mkdir(parents=True, exist_ok=True)
    meta = series_characteristics(RAW / "GSE159217_series_matrix.txt.gz")
    assert meta["tissue"].str.contains("Vastus Lateralis", case=False).all()
    assert meta["sex"].eq("Male").all()

    columns = {}
    with tarfile.open(RAW / "GSE159217_RAW.tar") as archive:
        for member in archive.getmembers():
            if member.isfile() and member.name.endswith(".txt.gz"):
                frame = pd.read_csv(io.BytesIO(gzip.decompress(archive.extractfile(member).read())),
                                    sep="\t", header=None, index_col=0)
                columns[member.name.split("_")[0]] = frame.iloc[:, 0]
    counts = pd.DataFrame(columns)
    counts = counts[~counts.index.astype(str).str.startswith("__")]

    hgnc = pd.read_csv(RAW / "hgnc_complete_set.txt", sep="\t", dtype=str)
    hgnc = hgnc[hgnc["status"].eq("Approved")].dropna(subset=["ensembl_gene_id", "symbol"])
    unique = hgnc.groupby("ensembl_gene_id")["symbol"].nunique()
    hgnc = hgnc[hgnc["ensembl_gene_id"].isin(unique[unique.eq(1)].index)]
    mapping = hgnc.drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")["symbol"].str.upper()
    ensembl = counts.index.astype(str).str.split(".").str[0]
    symbols = pd.Series(ensembl, index=counts.index).map(mapping)
    counts = counts.loc[symbols.notna()]
    counts.index = symbols.dropna().values
    counts = counts.groupby(level=0).sum()

    meta = meta.set_index("gsm").loc[counts.columns]
    samples = pd.DataFrame({
        "sample_id": meta.index,
        "label": meta["age group"].map({"Older": "case", "Young": "control"}).values,
        "sex": "male", "age": "", "pair_id": "", "original_group": meta["age group"].values,
    })
    assert samples["label"].notna().all()
    counts.to_csv(OUT / "expression.csv.gz")
    samples.to_csv(OUT / "samples.csv", index=False)
    (OUT / "meta.json").write_text(json.dumps({
        "dataset_id": "GSE159217", "accession": "GSE159217",
        "title": "RNAseq of old and young males with equal physical activity",
        "contrast": "older vs young healthy men", "endpoint_category": "ageing",
        "case_definition": "age group: Older (65-71 y)", "control_definition": "age group: Young (19-25 y)",
        "muscle": "vastus lateralis",
        "muscle_evidence": "GEO sample characteristics: 'tissue: Vastus Lateralis Muscle' "
                           "(https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159217)",
        "assay": "rnaseq_counts", "platform": "see GEO", "value_scale": "raw counts",
        "paired": False, "n_case": int(samples["label"].eq("case").sum()),
        "n_control": int(samples["label"].eq("control").sum()),
        "n_male": len(samples), "n_female": 0, "pmid": "",
        "source_urls": ["https://ftp.ncbi.nlm.nih.gov/geo/series/GSE159nnn/GSE159217/suppl/GSE159217_RAW.tar"],
        "sha256": {name: hashlib.sha256((RAW / name).read_bytes()).hexdigest()
                   for name in ("GSE159217_RAW.tar", "GSE159217_series_matrix.txt.gz")},
        "notes": "Prepared from files supplied with the external review package.",
    }, indent=2), encoding="utf-8")
    print(samples["label"].value_counts().to_dict(), counts.shape)


if __name__ == "__main__":
    main()
