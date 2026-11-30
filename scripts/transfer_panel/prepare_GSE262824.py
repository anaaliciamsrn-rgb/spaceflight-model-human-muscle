"""Prepare GSE262824 (severe heart failure vs healthy controls, vastus lateralis RNA-seq).

Source: NCBI GEO GSE262824, "Skeletal muscle transcriptional dysregulation of genes involved in
senescence is associated with prognosis in severe heart failure" (Rullman et al., Commun Med;
PMC12891519). Author-deposited raw gene counts GSE262824_raw_counts.txt.gz (Ensembl gene IDs,
columns named by patient code that GEO lists in Sample_description).

Inclusion checks (decided from metadata only):
  * Homo sapiens, bulk vastus lateralis tissue: every sample has "tissue: Vastus lateralis"
    and source name "Vastus lateralis".
  * RNA-seq (GPL21697, Illumina NextSeq 550) with gene-level raw integer counts.
  * Groups from "disease state": Heart Failure (n=58) vs Control (n=20).

Contrast (endpoint category disease-related weakness): case = heart failure patients
(NYHA III-IV, LVEF <= 30 %), control = healthy controls. Unpaired. Both sexes kept.
"""
from __future__ import annotations

import pandas as pd

from _disease_common import (counts_ensembl_to_symbols, download, norm_sex, out_dirs,
                             read_series_meta, series_matrix_url, sha256, suppl_url, write_outputs)

GSE = "GSE262824"


def main() -> None:
    """Build the severe heart failure (case) vs healthy control dataset, unpaired, from author-deposited counts.

    Count columns (patient codes) are matched to GSM through the GEO sample description.
    """
    out, raw = out_dirs(GSE)
    sm_url = series_matrix_url(GSE)
    cnt_url = suppl_url(GSE, "GSE262824_raw_counts.txt.gz")
    sm = download(sm_url, raw / f"{GSE}_series_matrix.txt.gz")
    cnt = download(cnt_url, raw / "GSE262824_raw_counts.txt.gz")

    meta = read_series_meta(sm)
    assert (meta["ch_tissue"] == "Vastus lateralis").all()
    grp = meta["ch_disease state"]
    assert set(grp) == {"Heart Failure", "Control"}
    meta["label"] = grp.map({"Heart Failure": "case", "Control": "control"})

    counts = pd.read_csv(cnt, sep="\t", index_col=0)
    code2gsm = dict(zip(meta["description"], meta["gsm"]))
    assert set(counts.columns) == set(code2gsm), "count columns do not match GEO descriptions"
    counts = counts.rename(columns=code2gsm)
    expr, info = counts_ensembl_to_symbols(counts)

    samples = pd.DataFrame({
        "sample_id": meta["gsm"],
        "label": meta["label"],
        "sex": meta["ch_sex"].map(norm_sex),
        "age": "",
        "pair_id": "",
        "original_group": "disease state: " + grp,
    })
    m = {
        "dataset_id": GSE,
        "accession": GSE,
        "title": "Skeletal muscle transcriptional dysregulation of genes involved in senescence is "
                 "associated with prognosis in severe heart failure",
        "contrast": "severe heart failure patients (case) vs healthy controls (control), unpaired",
        "endpoint_category": "disease_related_weakness",
        "case_definition": "GEO 'disease state: Heart Failure' (NYHA III-IV, LVEF <= 30%, age 60-75 per paper)",
        "control_definition": "GEO 'disease state: Control' (healthy individuals)",
        "muscle": "vastus lateralis",
        "muscle_evidence": {
            "quote": "tissue: Vastus lateralis",
            "field": "GEO Sample characteristics and source name (all 78 samples); Series overall design: "
                     "'Transcriptional profiling of vastus lateralis muscle between heart failure patients "
                     "and healthy individuals.'",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE262824",
            "paper_quote": "Skeletal muscle biopsies were performed in m. vastus lateralis with a 5-mm "
                           "Bergström needle with suction applied.",
            "paper_url": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12891519/fullTextXML",
        },
        "platform": "GPL21697 Illumina NextSeq 550; author-deposited raw counts (Ensembl gene IDs)",
        "value_scale": "raw integer read counts",
        "paired": False,
        "pmid": "41545492",
        "source_urls": [sm_url, cnt_url],
        "sha256": {sm.name: sha256(sm), cnt.name: sha256(cnt)},
        "notes": "Count columns (patient codes P_xxx) matched to GSM via GEO Sample_description. "
                 "Age not deposited per sample. Ensembl->HGNC approved symbol mapping: "
                 f"{info}. Duplicate symbols summed.",
    }
    write_outputs(out, expr, samples, m, "rnaseq_counts")


if __name__ == "__main__":
    main()
