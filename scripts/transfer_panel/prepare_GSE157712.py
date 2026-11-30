"""Prepare GSE157712 (non-dialysis chronic kidney disease vs healthy controls, vastus lateralis RNA-seq).

Source: NCBI GEO GSE157712, "Muscle fibrosis in chronic kidney disease" (paper: "Muscle fibrosis
and maladaptation occur progressively in CKD and are rescued by dialysis", PMID 34784301,
PMC8783691). Counts: GEO/NCBI uniformly processed raw counts
GSE157712_raw_counts_GRCh38.p13_NCBI.tsv.gz (integer counts, NCBI Gene IDs, GSM columns).
The author-deposited GSE157712_Muscle_CKD_raw_counts.txt.gz contains fractional (expected)
counts, so it is not used.

Inclusion checks (decided from metadata only):
  * Homo sapiens, bulk vastus lateralis ("tissue: vastus lateralis muscle", all samples).
  * RNA-seq (GPL20301, Illumina HiSeq 4000) with gene-level raw integer counts.
  * "group": Control (n=7), CKD (n=7, eGFR < 30, not on dialysis), Dialysis (n=4; re-biopsies of
    CKD participants after dialysis start, which the paper reports rescues the muscle phenotype).

Contrast (endpoint category disease-related weakness): case = CKD patients not on dialysis
(group CKD), control = healthy controls (group Control). Unpaired. Dialysis samples are excluded
(they are repeat biopsies of the same subjects in a treated state). Both sexes kept; age from GEO.
"""
from __future__ import annotations

import pandas as pd

from _disease_common import (counts_entrez_to_symbols, download, ncbi_counts_url, norm_sex, out_dirs,
                             read_series_meta, series_matrix_url, sha256, write_outputs)

GSE = "GSE157712"


def main() -> None:
    """Build the non-dialysis CKD (case) vs healthy control dataset, unpaired, from NCBI-pipeline counts.

    The dialysis group is excluded.
    """
    out, raw = out_dirs(GSE)
    sm_url = series_matrix_url(GSE)
    cnt_url = ncbi_counts_url(GSE)
    sm = download(sm_url, raw / f"{GSE}_series_matrix.txt.gz")
    cnt = download(cnt_url, raw / f"{GSE}_raw_counts_GRCh38.p13_NCBI.tsv.gz")

    meta = read_series_meta(sm)
    assert (meta["ch_tissue"] == "vastus lateralis muscle").all()
    sel = meta[meta["ch_group"].isin(["CKD", "Control"])].copy()
    sel["label"] = sel["ch_group"].map({"CKD": "case", "Control": "control"})

    counts = pd.read_csv(cnt, sep="\t", index_col=0)
    assert set(counts.columns) == set(meta["gsm"])
    expr, info = counts_entrez_to_symbols(counts[sel["gsm"].tolist()])

    samples = pd.DataFrame({
        "sample_id": sel["gsm"].values,
        "label": sel["label"].values,
        "sex": sel["ch_sex"].map(norm_sex).values,
        "age": pd.to_numeric(sel["ch_age"]).round(1).values,
        "pair_id": "",
        "original_group": ("group: " + sel["ch_group"] + "; race: " + sel["ch_race"]).values,
    })
    m = {
        "dataset_id": GSE,
        "accession": GSE,
        "title": "Muscle fibrosis in chronic kidney disease",
        "contrast": "non-dialysis CKD (eGFR < 30) patients (case) vs healthy controls (control), unpaired",
        "endpoint_category": "disease_related_weakness",
        "case_definition": "GEO 'group: CKD' (eGFR < 30 ml/min/1.73 m2, not receiving dialysis)",
        "control_definition": "GEO 'group: Control' (healthy age-matched controls per paper)",
        "muscle": "vastus lateralis",
        "muscle_evidence": {
            "quote": "tissue: vastus lateralis muscle",
            "field": "GEO Sample characteristics (all 18 samples); source name 'Control_vastus lateralis muscle' etc.",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157712",
            "paper_quote": "approximately 100-150 mg of muscle tissue was collected from vastus lateralis "
                           "using a 12-gauge biopsy needle",
            "paper_url": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8783691/fullTextXML",
        },
        "platform": "GPL20301 Illumina HiSeq 4000; NCBI GEO uniform pipeline raw counts (GRCh38.p13)",
        "value_scale": "raw integer read counts",
        "paired": False,
        "pmid": "34784301",
        "source_urls": [sm_url, cnt_url],
        "sha256": {sm.name: sha256(sm), cnt.name: sha256(cnt)},
        "notes": "Dialysis group (n=4, repeat biopsies of CKD subjects after dialysis start) excluded. "
                 "Small cohort (7 vs 7). Race recorded in original_group. Author counts are fractional "
                 "(RSEM-style expected counts) so NCBI-pipeline integer counts are used. "
                 f"Entrez->HGNC approved symbol mapping: {info}. Duplicate symbols summed.",
    }
    write_outputs(out, expr, samples, m, "rnaseq_counts")


if __name__ == "__main__":
    main()
