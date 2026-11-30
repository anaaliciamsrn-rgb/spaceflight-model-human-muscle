"""Prepare GSE174106 for the transfer panel (endpoint category: sarcopenia).

Source: GEO GSE174106 "Biological Aging of Human Skeletal Muscle" (PROOF cohort, ~80 y)
  - series matrix: <GEO>/GSE174nnn/GSE174106/matrix/GSE174106_series_matrix.txt.gz
  - raw counts:    <GEO>/GSE174nnn/GSE174106/suppl/GSE174106_Bechet_Raw_Counts.txt.gz

Inclusion checks:
  - Homo sapiens, bulk muscle biopsy RNA-seq (GPL24676, Illumina NovaSeq 6000), gene-level raw
    counts (rows 'SYMBOL|ENTREZID'; mapped through the Entrez ID to HGNC approved symbols).
  - Muscle: GEO source name "vastus lateralis muscle".
Contrast (fixed from metadata only): characteristic "appendicular lean mass (alm)" ==
"sarcopenic" (ALM loss over follow-up) = case vs "gain" or "stable high" = control.
"stable low" and "lyposynthesis sarcopenic" are dropped. Both sexes kept. Unpaired.
"""
from __future__ import annotations

import gzip

import pandas as pd

from _sarcfrail_common import (collapse, download, geo_series_base, hgnc_maps, out_dirs,
                               parse_series_matrix, sha256, write_outputs)

ID = "GSE174106"
ALM = "appendicular lean mass (alm)"


def main() -> None:
    """Build the sarcopenic (case) vs ALM-gain / stable-high (control) older-adult dataset, unpaired.

    Sarcopenia is defined by the GEO ALM characteristic; 'stable low' and other samples are dropped.
    """
    out, raw = out_dirs(ID)
    base = geo_series_base(ID)
    urls = {
        "GSE174106_series_matrix.txt.gz": f"{base}/matrix/GSE174106_series_matrix.txt.gz",
        "GSE174106_Bechet_Raw_Counts.txt.gz": f"{base}/suppl/GSE174106_Bechet_Raw_Counts.txt.gz",
    }
    files = {k: download(u, raw / k) for k, u in urls.items()}

    smp, series, _ = parse_series_matrix(files["GSE174106_series_matrix.txt.gz"])
    assert (smp["source_name_ch1"] == "vastus lateralis muscle").all()
    lab = {"sarcopenic": "case", "gain": "control", "stable high": "control"}
    smp = smp[smp["ch_" + ALM].isin(lab)].copy()

    with gzip.open(files["GSE174106_Bechet_Raw_Counts.txt.gz"], "rt") as fh:
        counts = pd.read_csv(fh, sep="\t", index_col=0)
    col_by_title = {}
    for c in counts.columns:
        t = c.split("|")[0]
        assert t not in col_by_title
        col_by_title[t] = c
    missing = set(smp["title"]) - set(col_by_title)
    assert not missing, f"samples without count column: {missing}"
    # consistency check between the count-column group tag and the GEO group characteristic
    for t, g in zip(smp["title"], smp["ch_group"]):
        assert col_by_title[t].split("|")[1] == g, (t, g)
    counts = counts[[col_by_title[t] for t in smp["title"]]]
    counts.columns = list(smp["gsm"])

    _, ent_map, _ = hgnc_maps()
    entrez = pd.Series([str(i).split("|")[-1] for i in counts.index], index=counts.index)
    sym = entrez.map(ent_map)
    expr = collapse(counts, sym, "sum")

    samples = pd.DataFrame({
        "sample_id": smp["gsm"].values,
        "label": smp["ch_" + ALM].map(lab).values,
        "sex": smp["ch_sex"].str.lower().values,
        "age": pd.to_numeric(smp["ch_age (years)"], errors="coerce").values,
        "pair_id": "",
        "original_group": (smp["ch_" + ALM] + " | " + smp["ch_group"]).values,
    })
    meta = {
        "dataset_id": ID,
        "accession": ID,
        "title": series["title"][0],
        "contrast": "sarcopenic (ALM loss) vs ALM gain + stable high ALM, ~80-year-old adults",
        "endpoint_category": "sarcopenia",
        "case_definition": "GEO characteristic 'appendicular lean mass (alm)' = sarcopenic",
        "control_definition": "GEO characteristic 'appendicular lean mass (alm)' = gain or stable high",
        "muscle": "vastus lateralis",
        "muscle_evidence": "GEO sample source name 'vastus lateralis muscle' - "
                           "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174106",
        "assay": "rnaseq_counts",
        "platform": "GPL24676 (Illumina NovaSeq 6000)",
        "value_scale": "raw integer counts (Entrez IDs mapped to HGNC approved symbols, summed)",
        "paired": False,
        "pmid": ";".join(series.get("pubmed_id", [])),
        "source_urls": list(urls.values()),
        "sha256": {k: sha256(p) for k, p in files.items()},
        "notes": "Dropped 'stable low' (n=9) and 'lyposynthesis sarcopenic' (n=1). 'Sarcopenic' here is "
                 "defined longitudinally by ALM decline in the PROOF cohort. Count columns "
                 "('title|group') matched to GSM by sample title; group tags checked against GEO.",
    }
    write_outputs(ID, expr, samples, meta, integer=True)


if __name__ == "__main__":
    main()
