"""Prepare GSE100281 (COPD vs healthy controls, quadriceps vastus lateralis, Affymetrix HuGene 1.1 ST).

Source: NCBI GEO GSE100281, "COPD is accompanied by coordinated transcriptional perturbation in
the quadriceps affecting the mitochondria and ECM" (Willis-Owen et al., Sci Rep 2018;
PMID 30111857, PMC6093887). Series-matrix values: RMA (transcript-cluster level, APT 1.16.1),
ComBat batch-adjusted, log2.

Inclusion checks (decided from metadata only):
  * Homo sapiens, bulk quadriceps biopsy; GEO says only "Human quadriceps". Vastus lateralis is
    verified from the paper's Supplementary Information (Springer ESM 41598_2018_29789_MOESM1_ESM.pdf):
    "Percutaneous biopsy of the vastus lateralis (quadriceps) was performed using the Bergstrom technique".
  * Expression microarray GPL11532 with per-sample log2 values + GEO annot.gz probe->gene table.
  * Groups from "disease state": COPD (n=79) vs Healthy (n=16).

Contrast (endpoint category disease-related weakness / muscle wasting): case = stable COPD
patients (GOLD I-IV), control = healthy age- and gender-matched controls. Unpaired.
Sex and age are not deposited per sample (cohort contains men and women), left empty.
"""
from __future__ import annotations

import pandas as pd

from _disease_common import (download, gpl_annot_url, microarray_to_genes, out_dirs, probe_to_symbol,
                             read_gpl_annot, read_series_matrix, read_series_meta, series_matrix_url,
                             sha256, write_outputs)

GSE = "GSE100281"
GPL = "GPL11532"
SUPP_URL = ("https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-018-29789-6/"
            "MediaObjects/41598_2018_29789_MOESM1_ESM.pdf")


def main() -> None:
    """Build the COPD (case) vs healthy (control) vastus lateralis dataset, unpaired, from GEO."""
    out, raw = out_dirs(GSE)
    sm_url = series_matrix_url(GSE)
    ann_url = gpl_annot_url(GPL)
    sm = download(sm_url, raw / f"{GSE}_series_matrix.txt.gz")
    ann = download(ann_url, raw / f"{GPL}.annot.gz")

    meta = read_series_meta(sm)
    grp = meta["ch_disease state"]
    assert set(grp) == {"COPD", "Healthy"}
    meta["label"] = grp.map({"COPD": "case", "Healthy": "control"})

    mat = read_series_matrix(sm)
    p2s, ainfo = probe_to_symbol(read_gpl_annot(ann))
    expr, scale = microarray_to_genes(mat[meta["gsm"].tolist()], p2s,
                                      log_note="log2 RMA (transcript clusters), ComBat batch-adjusted, as deposited")

    samples = pd.DataFrame({
        "sample_id": meta["gsm"],
        "label": meta["label"],
        "sex": "",
        "age": "",
        "pair_id": "",
        "original_group": "disease state: " + grp,
    })
    m = {
        "dataset_id": GSE,
        "accession": GSE,
        "title": "COPD is accompanied by coordinated transcriptional perturbation in the quadriceps affecting "
                 "the mitochondria and ECM",
        "contrast": "stable COPD patients (case) vs healthy age- and gender-matched controls (control), unpaired",
        "endpoint_category": "disease_related_weakness",
        "case_definition": "GEO 'disease state: COPD' (unselected stable GOLD I-IV COPD outpatients)",
        "control_definition": "GEO 'disease state: Healthy'",
        "muscle": "vastus lateralis",
        "muscle_evidence": {
            "quote": "Percutaneous biopsy of the vastus lateralis (quadriceps) was performed using the Bergstrom technique",
            "field": "Supplementary Information of Willis-Owen et al. 2018 (GEO only states 'Human quadriceps')",
            "url": SUPP_URL,
        },
        "platform": "GPL11532 Affymetrix Human Gene 1.1 ST (transcript cluster)",
        "value_scale": scale,
        "paired": False,
        "pmid": "30111857",
        "source_urls": [sm_url, ann_url, SUPP_URL],
        "sha256": {sm.name: sha256(sm), ann.name: sha256(ann)},
        "notes": "Sex and age not deposited per sample (paper: controls age- and gender-matched). "
                 f"Probe->HGNC mapping via GPL11532 annot Gene ID (fallback approved symbol): {ainfo}; "
                 "multi-gene transcript clusters dropped; duplicate symbols mean-collapsed. "
                 "The supplement PDF was read only to verify the biopsy site; it is not needed to rebuild the data.",
    }
    write_outputs(out, expr, samples, m, "microarray_log2")


if __name__ == "__main__":
    main()
