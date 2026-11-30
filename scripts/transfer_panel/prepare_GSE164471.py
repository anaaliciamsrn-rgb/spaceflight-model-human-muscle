"""Prepare GSE164471 (GESTALT, "Skeletal Muscle Transcriptome in Healthy Aging") for the transfer panel.

Source: GEO GSE164471 (Tumasian et al. 2021, PMID 33795677), Illumina HiSeq 2500 (GPL16791),
supplementary file GSE164471_GESTALT_Muscle_ENSG_counts_annotated.csv.gz (raw gene counts,
Ensembl gene IDs) and the series matrix for sample metadata.

Inclusion checks:
  - Homo sapiens, bulk skeletal muscle biopsy, RNA-seq with gene-level raw counts.
  - Muscle: every sample has GEO characteristic "tissue: Vastus lateralis".
  - Healthy participants (GESTALT enrols only healthy adults; series title "Healthy Aging").

Contrast (category ageing, continuous age): case = age >= 60, control = age <= 40,
41-59 dropped. Age and sex are taken from the GEO characteristics fields ("age", "gender").
Note: for two samples the sample title disagrees with the characteristics on sex
(GSM5011621, GSM5011661) and for a few on age by 1-2 years; the characteristics are used.
"""
from __future__ import annotations

import pandas as pd

from _ageing_common import (collapse, download, geo_series_base, hgnc_tables, out_dirs,
                            parse_series_matrix, sha256, strip_version, write_outputs)

ID = "GSE164471"


def main() -> None:
    """Build the older (age >= 60, case) vs young (age <= 40, control) healthy-adult dataset, unpaired.

    Ages 41-59 are dropped; counts are the '_COUNT' columns of the supplementary table.
    """
    out, raw = out_dirs(ID)
    base = geo_series_base(ID)
    urls = {
        "series_matrix": f"{base}/matrix/{ID}_series_matrix.txt.gz",
        "counts": f"{base}/suppl/{ID}_GESTALT_Muscle_ENSG_counts_annotated.csv.gz",
    }
    files = {k: download(u, raw / u.rsplit("/", 1)[1]) for k, u in urls.items()}

    sm, series, _ = parse_series_matrix(files["series_matrix"])
    assert (sm["ch_tissue"].str.lower() == "vastus lateralis").all()
    sm["age_num"] = pd.to_numeric(sm["ch_age"])
    sm["sex"] = sm["ch_gender"].map({"M": "male", "F": "female"})
    sel = sm[(sm["age_num"] >= 60) | (sm["age_num"] <= 40)].copy()
    sel["label"] = (sel["age_num"] >= 60).map({True: "case", False: "control"})
    sel["original_group"] = "age: " + sel["ch_age"]

    counts = pd.read_csv(files["counts"], index_col=0)
    count_cols = [c for c in counts.columns if c.endswith("_COUNT")]
    counts = counts[count_cols]
    counts.columns = [c[: -len("_COUNT")] for c in count_cols]
    title_to_gsm = dict(zip(sm["title"], sm["gsm"]))
    assert set(counts.columns) == set(title_to_gsm), "count columns do not match GEO titles"
    counts = counts.rename(columns=title_to_gsm)

    ens_map, _, _, _ = hgnc_tables()
    sym = pd.Series(counts.index.map(lambda x: ens_map.get(strip_version(x))), index=counts.index)
    expr = collapse(counts[list(sel["gsm"])], sym, "sum")

    samples = pd.DataFrame({
        "sample_id": sel["gsm"], "label": sel["label"], "sex": sel["sex"],
        "age": sel["age_num"], "pair_id": "", "original_group": sel["original_group"],
    })
    meta = {
        "dataset_id": ID, "accession": ID, "title": series["title"][0],
        "contrast": "older (age >= 60) vs young (age <= 40) healthy adults; ages 41-59 dropped",
        "endpoint_category": "ageing",
        "case_definition": "GEO characteristic age >= 60 years",
        "control_definition": "GEO characteristic age <= 40 years",
        "muscle": "vastus lateralis",
        "muscle_evidence": {"quote": "tissue: Vastus lateralis",
                            "source": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164471 (sample characteristics, all 53 samples)"},
        "assay": "rnaseq_counts", "platform": "GPL16791 Illumina HiSeq 2500",
        "value_scale": "raw integer read counts (Ensembl gene level, summed per HGNC symbol)",
        "paired": False, "pmid": "33795677",
        "source_urls": list(urls.values()),
        "sha256": {p.name: sha256(p) for p in files.values()},
        "notes": ("Healthy GESTALT participants. Age/sex from GEO characteristics; titles disagree on sex "
                  "for GSM5011621 and GSM5011661 (characteristics used; a label-agnostic XIST/chrY check agrees with the characteristics for all 39 selected samples). Ensembl IDs mapped with HGNC "
                  "complete set (Approved, version stripped); duplicates summed."),
    }
    write_outputs(ID, expr, samples, meta, integer=True)


if __name__ == "__main__":
    main()
