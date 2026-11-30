"""Prepare GSE144304 for the transfer panel (endpoint category: frailty).

Source: GEO GSE144304 "Muscle function in fit and (pre-)frail males and females"
  - series matrix: <GEO>/GSE144nnn/GSE144304/matrix/GSE144304_series_matrix.txt.gz
  - raw counts:    <GEO>/GSE144nnn/GSE144304/suppl/GSE144304_JoinedCounts.txt.gz

Inclusion checks:
  - Homo sapiens, bulk muscle biopsy RNA-seq (Illumina, GPL18573), gene-level raw counts (Ensembl IDs).
  - Muscle: GEO sample characteristic "tissue: vastus lateralis muscle" and source name
    "human muscle, upper leg (vastus lateralis)".
Contrast (fixed from metadata only): characteristic "group" == Frail ((pre-)frail older adults,
Fried criteria) = case vs "group" == Fit (fit older adults) = control. Young adults are dropped.
Both sexes kept. Unpaired.
"""
from __future__ import annotations

import gzip

import pandas as pd

from _sarcfrail_common import (collapse, download, geo_series_base, hgnc_maps, out_dirs,
                               parse_series_matrix, sha256, strip_version, write_outputs)

ID = "GSE144304"


def main() -> None:
    """Build the (pre-)frail (case) vs fit (control) older-adult dataset, unpaired, from RNA-seq counts.

    Young adults are dropped; count columns are matched to GSM via the sample-title prefix.
    """
    out, raw = out_dirs(ID)
    base = geo_series_base(ID)
    urls = {
        "GSE144304_series_matrix.txt.gz": f"{base}/matrix/GSE144304_series_matrix.txt.gz",
        "GSE144304_JoinedCounts.txt.gz": f"{base}/suppl/GSE144304_JoinedCounts.txt.gz",
    }
    files = {k: download(u, raw / k) for k, u in urls.items()}

    smp, series, _ = parse_series_matrix(files["GSE144304_series_matrix.txt.gz"])
    assert (smp["ch_tissue"] == "vastus lateralis muscle").all()
    smp = smp[smp["ch_group"].isin(["Frail", "Fit"])].copy()
    smp["prefix"] = smp["title"].str.split("_").str[0]

    with gzip.open(files["GSE144304_JoinedCounts.txt.gz"], "rt") as fh:
        counts = pd.read_csv(fh, sep="\t", index_col=0)
    prefix_to_col = {}
    for c in counts.columns:
        p = c.split("_")[0]
        assert p not in prefix_to_col, f"duplicate prefix {p}"
        prefix_to_col[p] = c
    missing = set(smp["prefix"]) - set(prefix_to_col)
    assert not missing, f"samples without count column: {missing}"
    counts = counts[[prefix_to_col[p] for p in smp["prefix"]]]
    counts.columns = list(smp["gsm"])

    ens_map, _, _ = hgnc_maps()
    ids = pd.Series([strip_version(i) for i in counts.index], index=counts.index)
    sym = ids.map(ens_map)
    expr = collapse(counts, sym, "sum")

    samples = pd.DataFrame({
        "sample_id": smp["gsm"].values,
        "label": smp["ch_group"].map({"Frail": "case", "Fit": "control"}).values,
        "sex": smp["ch_gender"].str.lower().values,
        "age": pd.to_numeric(smp["ch_age"], errors="coerce").values,
        "pair_id": "",
        "original_group": smp["ch_group"].values,
    })
    meta = {
        "dataset_id": ID,
        "accession": ID,
        "title": series["title"][0],
        "contrast": "(pre-)frail older adults vs fit older adults",
        "endpoint_category": "frailty",
        "case_definition": "GEO characteristic group = Frail ((pre-)frail by Fried criteria, older adults)",
        "control_definition": "GEO characteristic group = Fit (fit older adults)",
        "muscle": "vastus lateralis",
        "muscle_evidence": "GEO sample characteristic 'tissue: vastus lateralis muscle'; source name "
                           "'human muscle, upper leg (vastus lateralis)' - "
                           "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144304",
        "assay": "rnaseq_counts",
        "platform": "GPL18573 (Illumina NextSeq 500)",
        "value_scale": "raw integer counts (Ensembl gene IDs mapped to HGNC approved symbols, summed)",
        "paired": False,
        "pmid": ";".join(series.get("pubmed_id", [])),
        "source_urls": list(urls.values()),
        "sha256": {k: sha256(p) for k, p in files.items()},
        "notes": "Young adults (group = Young) dropped. 'group' characteristic used, not 'logitgroup'. "
                 "Count columns matched to GSM by the sample-title prefix (e.g. s301).",
    }
    write_outputs(ID, expr, samples, meta, integer=True)


if __name__ == "__main__":
    main()
