"""Prepare GSE27536 (COPD vs healthy sedentary controls at baseline, vastus lateralis, Affymetrix U133 Plus 2.0).

Source: NCBI GEO GSE27536, "Vastus lateralis biopsies from healthy and COPD patients before and
after 8 weeks of exercise training" (Turan et al., Genome Med 2011; PMID 21909251, PMC3164707).
Series-matrix values: RMA (quantile normalised), log2.

Inclusion checks (decided from metadata only):
  * Homo sapiens, bulk vastus lateralis ("tissue: musculus vastus lateralis", all samples).
  * Expression microarray GPL570 with per-sample log2 values + GEO annot.gz probe->gene table.
  * Groups: "disease state" COPD / healthy x "exercise state" sedentary (pre-training) / trained.

Contrast (endpoint category disease-related weakness / muscle wasting): case = COPD patients
before training ("exercise state: sedentary"; normal and low BMI subgroups pooled, n=15),
control = healthy sedentary subjects before training (n=12). Unpaired; post-training samples
excluded. Sex not deposited per sample (cohort: 17/18 COPD men, 10/12 controls men), left empty.
"""
from __future__ import annotations

import pandas as pd

from _disease_common import (download, gpl_annot_url, microarray_to_genes, out_dirs, probe_to_symbol,
                             read_gpl_annot, read_series_matrix, read_series_meta, series_matrix_url,
                             sha256, write_outputs)

GSE = "GSE27536"
GPL = "GPL570"


def main() -> None:
    """Build the sedentary COPD (case) vs sedentary healthy (control) dataset, unpaired, from a U133 Plus 2.0 microarray.

    Post-training samples are excluded; normal- and low-BMI COPD are pooled.
    """
    out, raw = out_dirs(GSE)
    sm_url = series_matrix_url(GSE)
    ann_url = gpl_annot_url(GPL)
    sm = download(sm_url, raw / f"{GSE}_series_matrix.txt.gz")
    ann = download(ann_url, raw / f"{GPL}.annot.gz")

    meta = read_series_meta(sm)
    assert (meta["ch_tissue"] == "musculus vastus lateralis").all()
    sel = meta[meta["ch_exercise state"] == "sedentary"].copy()
    dis = sel["ch_disease state"]
    assert set(dis) == {"chronic obstructive pulmonary disease (COPD)", "healthy"}
    sel["label"] = dis.map({"chronic obstructive pulmonary disease (COPD)": "case", "healthy": "control"})

    mat = read_series_matrix(sm)
    p2s, ainfo = probe_to_symbol(read_gpl_annot(ann))
    expr, scale = microarray_to_genes(mat[sel["gsm"].tolist()], p2s,
                                      log_note="log2 RMA (quantile normalised), as deposited")

    samples = pd.DataFrame({
        "sample_id": sel["gsm"].values,
        "label": sel["label"].values,
        "sex": "",
        "age": "",
        "pair_id": "",
        "original_group": ("disease state: " + dis + "; exercise state: sedentary; bmi: " + sel["ch_bmi"]).values,
    })
    m = {
        "dataset_id": GSE,
        "accession": GSE,
        "title": "Vastus lateralis biopsies from healthy and COPD patients before and after 8 weeks of exercise training",
        "contrast": "COPD patients before training (case) vs healthy sedentary subjects before training (control), unpaired",
        "endpoint_category": "disease_related_weakness",
        "case_definition": "'disease state: chronic obstructive pulmonary disease (COPD)' + 'exercise state: sedentary' "
                           "(pre-training; normal-BMI and low-BMI COPD pooled)",
        "control_definition": "'disease state: healthy' + 'exercise state: sedentary' (pre-training)",
        "muscle": "vastus lateralis",
        "muscle_evidence": {
            "quote": "tissue: musculus vastus lateralis",
            "field": "GEO Sample characteristics (all 54 samples); Series design: 'Samples were collected from "
                     "open biopsies from the musculus vastus lateralis of COPD patients and healthy individuals'",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE27536",
            "paper_quote": "Skeletal muscle transcriptomics was performed on open biopsies from the m. vastus "
                           "lateralis (quadriceps).",
            "paper_url": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3164707/fullTextXML",
        },
        "platform": "GPL570 Affymetrix Human Genome U133 Plus 2.0",
        "value_scale": scale,
        "paired": False,
        "pmid": "21909251",
        "source_urls": [sm_url, ann_url],
        "sha256": {sm.name: sha256(sm), ann.name: sha256(ann)},
        "notes": "Post-training ('trained') samples excluded. Low-BMI COPD (n=6) and normal-BMI COPD (n=9) pooled; "
                 "BMI subgroup kept in original_group. Sex not deposited per sample (paper: 17/18 COPD and 10/12 "
                 "controls were men). The paper also describes GSE27543 (3-week training) as a separate set. "
                 f"Probe->HGNC mapping via GPL570 annot Gene ID (fallback approved symbol): {ainfo}; "
                 "multi-gene probes dropped; duplicate symbols mean-collapsed.",
    }
    write_outputs(out, expr, samples, m, "microarray_log2")


if __name__ == "__main__":
    main()
