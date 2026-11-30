"""Prepare GSE277819 (10-week resistance training in older men and women, vastus lateralis RNA-seq).

Source: NCBI GEO GSE277819, "Molecular signatures underlying heterogeneous hypertrophy
responsiveness to resistance training in older men and women: a within-subject design"
(PMID 40839394). Author-deposited raw counts GSE277819_raw_counts.txt.gz (STAR + featureCounts,
GRCh38, Ensembl gene IDs; columns 'A_102', 'BD_102', 'BE_102' = GEO sample titles with an
underscore inserted).

Inclusion checks (decided from metadata only):
  * Homo sapiens, bulk skeletal muscle; vastus lateralis stated in the GEO series design.
  * RNA-seq (GPL24676, Illumina NovaSeq 6000) with gene-level raw integer counts.
  * 27 older participants; "condition": Baseline (one leg, pre-training), 1set and 4set
    (post-training biopsies from the leg trained with 1 or 4 sets, 48 h after the last session).

Contrast (endpoint category exercise training, direction fixed by the panel contract):
case = BEFORE training (Baseline), control = AFTER training of the 4-set leg (4set);
paired by participant id. The 4-set leg was chosen a priori as the conventional multi-set
resistance-training dose; the 1-set leg samples are excluded.
Sex and age are not deposited per sample in GEO; left empty.
"""
from __future__ import annotations

import pandas as pd

from _disease_common import (counts_ensembl_to_symbols, download, out_dirs, read_series_meta,
                             series_matrix_url, sha256, suppl_url, write_outputs)

GSE = "GSE277819"
COUNTS = "GSE277819_raw_counts.txt.gz"


def main() -> None:
    """Build the paired training dataset from author-deposited counts.

    Note the direction: case = Baseline (pre) biopsy, control = '4set' (post-training) biopsy; only the 4-set
    leg is used so each participant gives one pair.
    """
    out, raw = out_dirs(GSE)
    sm_url = series_matrix_url(GSE)
    cnt_url = suppl_url(GSE, COUNTS)
    sm = download(sm_url, raw / f"{GSE}_series_matrix.txt.gz")
    cnt = download(cnt_url, raw / COUNTS)

    meta = read_series_meta(sm)
    sel = meta[meta["ch_condition"].isin(["Baseline", "4set"])].copy()
    pid = sel.groupby("ch_participant id")["ch_condition"].apply(lambda s: sorted(s) == ["4set", "Baseline"])
    assert pid.all(), "not every participant has exactly one Baseline and one 4set sample"
    sel["label"] = sel["ch_condition"].map({"Baseline": "case", "4set": "control"})

    counts = pd.read_csv(cnt, sep="\t", index_col=0)
    counts.columns = [c.replace("_", "") for c in counts.columns]
    title2gsm = dict(zip(meta["title"], meta["gsm"]))
    assert set(counts.columns) == set(title2gsm), "count columns do not match GEO sample titles"
    counts = counts[sel["title"].tolist()].rename(columns=title2gsm)
    expr, info = counts_ensembl_to_symbols(counts)

    samples = pd.DataFrame({
        "sample_id": sel["gsm"].values,
        "label": sel["label"].values,
        "sex": "",
        "age": "",
        "pair_id": ("P" + sel["ch_participant id"]).values,
        "original_group": ("condition: " + sel["ch_condition"]).values,
    }).sort_values(["pair_id", "label"]).reset_index(drop=True)
    m = {
        "dataset_id": GSE,
        "accession": GSE,
        "title": "Molecular signatures underlying heterogeneous hypertrophy responsiveness to resistance "
                 "training in older men and women: a within-subject design",
        "contrast": "before 10-week resistance training (case) vs after training, 4-set leg (control); "
                    "paired, older men and women (~69 y)",
        "endpoint_category": "exercise_training",
        "case_definition": "'condition: Baseline' (pre-intervention biopsy)",
        "control_definition": "'condition: 4set' (biopsy 48 h after the last session, leg trained with 4 sets "
                              "of knee extension 2x/week for 10 weeks)",
        "muscle": "vastus lateralis",
        "muscle_evidence": {
            "quote": "At baseline, participants underwent a vastus lateralis muscle biopsy in one of the legs "
                     "in a randomized manner in a fasted condition. Forty-eight hours after the last training "
                     "session, subjects underwent two muscle biopsies (one biopsy from each leg) in a similar "
                     "fasted condition.",
            "field": "GEO Series overall design (sample characteristics only say 'tissue: Skeletal muscle')",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE277819",
        },
        "platform": "GPL24676 Illumina NovaSeq 6000; author-deposited raw counts (STAR/featureCounts, Ensembl IDs)",
        "value_scale": "raw integer read counts",
        "paired": True,
        "pmid": "40839394",
        "source_urls": [sm_url, cnt_url],
        "sha256": {sm.name: sha256(sm), cnt.name: sha256(cnt)},
        "notes": "Within-subject design: the post-training samples come from two legs (1set/4set); only the "
                 "4-set leg is used so each participant contributes one pre/post pair. Baseline leg was "
                 "randomised, so it may be either leg. Sex/age not deposited per sample (cohort of older men "
                 f"and women). Ensembl->HGNC approved symbol mapping: {info}. Duplicate symbols summed.",
    }
    write_outputs(out, expr, samples, m, "rnaseq_counts")


if __name__ == "__main__":
    main()
