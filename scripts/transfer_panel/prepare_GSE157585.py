"""Prepare GSE157585 (MASTERS trial: 14 weeks progressive resistance training in older adults,
placebo arm only, vastus lateralis RNA-seq).

Source: NCBI GEO GSE157585, "Metformin Alters Skeletal Muscle Transcriptome Adaptations to
Resistance Training in Older Adults" (Kulkarni et al., Aging 2020; PMID 33071237, PMC7655218).
Author-deposited raw counts GSE157585_Kulkarni_Peck_et_al_MASTERS_raw_counts.txt.gz
(row IDs 'ENSGxxxx.version_SYMBOL', columns named like the GEO sample-title prefix, e.g. P_012_1).

Inclusion checks (decided from metadata only):
  * Homo sapiens, bulk vastus lateralis tissue: every sample has "tissue: Vastus lateralis muscle".
  * RNA-seq (GPL20301, Illumina HiSeq 4000) with gene-level raw integer counts.
  * Arms: "study arm" plaPRT (placebo + PRT), metPRT (metformin + PRT), Young (single baseline).
    Only the placebo arm (plaPRT) is used, so that the contrast reflects training alone.
  * "biopsy: 1" = baseline before drug/training, "biopsy: 3" = after 14 weeks of PRT.
    Only plaPRT subjects with BOTH biopsy 1 and biopsy 3 are kept (paired).

Contrast (endpoint category exercise training, direction fixed by the panel contract):
case = BEFORE training (biopsy 1), control = AFTER training (biopsy 3); pair_id = subject.
Sex and age are not deposited per sample in GEO (cohort: men and women >= 65 y), left empty.
"""
from __future__ import annotations

import re

import pandas as pd

from _disease_common import (counts_ensembl_to_symbols, download, out_dirs, read_series_meta,
                             series_matrix_url, sha256, suppl_url, write_outputs)

GSE = "GSE157585"
COUNTS = "GSE157585_Kulkarni_Peck_et_al_MASTERS_raw_counts.txt.gz"


def main() -> None:
    """Build the paired placebo-arm training dataset from author-deposited counts.

    Note the direction: case = baseline biopsy (biopsy 1), control = post-training biopsy (biopsy 3).
    """
    out, raw = out_dirs(GSE)
    sm_url = series_matrix_url(GSE)
    cnt_url = suppl_url(GSE, COUNTS)
    sm = download(sm_url, raw / f"{GSE}_series_matrix.txt.gz")
    cnt = download(cnt_url, raw / COUNTS)

    meta = read_series_meta(sm)
    assert (meta["ch_tissue"] == "Vastus lateralis muscle").all()
    meta["code"] = meta["title"].str.split(":").str[0].str.strip()
    meta["subject"] = meta["title"].str.extract(r"Subject-([A-Za-z0-9]+)")[0]
    pla = meta[(meta["ch_study arm"] == "plaPRT") & meta["ch_biopsy"].isin(["1", "3"])].copy()
    both = pla.groupby("subject")["ch_biopsy"].apply(lambda s: set(s) == {"1", "3"})
    paired_subjects = both[both].index
    sel = pla[pla["subject"].isin(paired_subjects)].copy()
    assert sel.groupby("subject").size().eq(2).all()
    sel["label"] = sel["ch_biopsy"].map({"1": "case", "3": "control"})

    counts = pd.read_csv(cnt, sep="\t", index_col=0)
    code2gsm = dict(zip(meta["code"], meta["gsm"]))
    missing = set(sel["code"]) - set(counts.columns)
    assert not missing, f"selected samples missing in count table: {missing}"
    counts = counts[sel["code"].tolist()].rename(columns=code2gsm)
    expr, info = counts_ensembl_to_symbols(counts)

    samples = pd.DataFrame({
        "sample_id": sel["gsm"].values,
        "label": sel["label"].values,
        "sex": "",
        "age": "",
        "pair_id": ("S" + sel["subject"]).values,
        "original_group": ("study arm: plaPRT; biopsy: " + sel["ch_biopsy"] + "; batch: " + sel["ch_batch"]).values,
    }).sort_values(["pair_id", "label"], ascending=[True, True]).reset_index(drop=True)
    m = {
        "dataset_id": GSE,
        "accession": GSE,
        "title": "Metformin Alters Skeletal Muscle Transcriptome Adaptations to Resistance Training in Older Adults",
        "contrast": "before 14-week progressive resistance training (case) vs after training (control), "
                    "placebo arm (plaPRT) only, paired, older adults >= 65 y",
        "endpoint_category": "exercise_training",
        "case_definition": "plaPRT subject, 'biopsy: 1' (baseline, before placebo wash-in and training)",
        "control_definition": "same plaPRT subject, 'biopsy: 3' (after 14 weeks of PRT, 3 days after the final bout)",
        "muscle": "vastus lateralis",
        "muscle_evidence": {
            "quote": "tissue: Vastus lateralis muscle",
            "field": "GEO Sample characteristics and source name (all 136 samples)",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157585",
            "paper_quote": "Vastus lateralis biopsies were obtained at baseline (prior to drug treatment) "
                           "and at 16 weeks (following 14 weeks of training)",
            "paper_url": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7655218/fullTextXML",
        },
        "platform": "GPL20301 Illumina HiSeq 4000; author-deposited raw counts (Ensembl gene IDs)",
        "value_scale": "raw integer read counts",
        "paired": True,
        "pmid": "33071237",
        "source_urls": [sm_url, cnt_url],
        "sha256": {sm.name: sha256(sm), cnt.name: sha256(cnt)},
        "notes": "Placebo arm chosen to avoid the metformin effect (metformin blunted hypertrophy). "
                 f"{len(paired_subjects)} plaPRT subjects have both biopsies; unpaired plaPRT samples "
                 "and the metPRT/Young arms are excluded. Sequencing batch (1/2) recorded in original_group. "
                 "Sex/age not deposited per sample in GEO (cohort of men and women aged >= 65). "
                 f"Ensembl->HGNC approved symbol mapping: {info}. Duplicate symbols summed.",
    }
    write_outputs(out, expr, samples, m, "rnaseq_counts")


if __name__ == "__main__":
    main()
