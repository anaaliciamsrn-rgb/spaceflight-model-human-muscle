"""Prepare GSE78929 (ICU-acquired weakness, 6 months after ICU discharge, vs healthy controls;
vastus lateralis, Illumina HumanHT-12 v4 microarray).

Source: NCBI GEO GSE78929, "Transcriptomic analysis reveals abnormal repair and remodeling in
survivors of critical illness with sustained muscle weakness" (Walsh et al., Sci Rep 2016;
PMID 27411715, PMC4944143).

Expression source: the series matrix (and GSE78929_Normalized-dataset-for-GEO.csv.gz) holds
RESIDUALS of a linear mixed model (age/sex corrected, per-gene centred), not per-sample log2
expression, so they are not used. Instead the author-deposited non-normalised intensities
GSE78929_Raw-dataset-for-GEO.csv.gz (columns = Illumina chip IDs, listed in GEO
Sample_description) are log2-transformed and quantile-normalised across all 32 arrays. This is a
label-agnostic, per-array normalisation; it does not use any group information.

Inclusion checks (decided from metadata only):
  * Homo sapiens, bulk vastus lateralis ("Vastus lateralis muscle" source name, all samples).
  * Expression microarray (GPL10558) with per-sample log2 values + probe->gene annotation.
  * Groups from sample titles: "ICUAW Month 6 post-ICU" (n=10) and "Healthy control" (n=8).

Contrast (endpoint category disease-related weakness): case = ICU survivors with sustained
ICU-acquired weakness at month 6 after ICU discharge, control = healthy controls. Unpaired.
The day-7 biopsies are excluded (acute post-ICU state; subjects 11-14 are titled only
"Day 7 post-ICU" without the ICUAW label). Both sexes kept; age from GEO.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from _disease_common import (download, gpl_annot_url, microarray_to_genes, norm_sex, out_dirs,
                             probe_to_symbol, read_gpl_annot, read_series_meta, series_matrix_url,
                             sha256, suppl_url, write_outputs)

GSE = "GSE78929"
GPL = "GPL10558"
RAWFILE = "GSE78929_Raw-dataset-for-GEO.csv.gz"


def quantile_normalize(df: pd.DataFrame) -> pd.DataFrame:
    """Standard quantile normalisation (column-wise), ties averaged via rank mean."""
    ranks = df.rank(method="first").astype(int) - 1
    mean_sorted = np.sort(df.values, axis=0).mean(axis=1)
    out = df.copy()
    for c in df.columns:
        out[c] = mean_sorted[ranks[c].values]
    return out


def main() -> None:
    """Build the ICU-acquired weakness (month 6, case) vs healthy control dataset, unpaired, from raw Illumina intensities.

    The series-matrix values are not used; intensities are log2-transformed and quantile-normalised across all
    arrays before subsetting to the selected samples.
    """
    out, raw = out_dirs(GSE)
    sm_url = series_matrix_url(GSE)
    raw_url = suppl_url(GSE, RAWFILE)
    ann_url = gpl_annot_url(GPL)
    sm = download(sm_url, raw / f"{GSE}_series_matrix.txt.gz")
    rawf = download(raw_url, raw / RAWFILE)
    ann = download(ann_url, raw / f"{GPL}.annot.gz")

    meta = read_series_meta(sm)
    assert (meta["source"] == "Vastus lateralis muscle").all()
    t = meta["title"]
    is_m6 = t.str.contains("ICUAW Month 6", regex=False)
    is_ctl = t.str.contains("Healthy control", regex=False)
    sel = meta[is_m6 | is_ctl].copy()
    sel["label"] = np.where(sel["title"].str.contains("ICUAW Month 6", regex=False), "case", "control")
    sel["subject"] = sel["title"].str.extract(r"Subject (\d+)")[0]

    r = pd.read_csv(rawf, index_col=0)
    inten = r[[c for c in r.columns if not c.endswith(".Detection.pval")]]
    inten.index = inten.index.astype(str)
    chip2gsm = dict(zip(meta["description"], meta["gsm"]))
    assert set(inten.columns) == set(chip2gsm), "raw columns do not match GEO descriptions"
    inten = inten.rename(columns=chip2gsm)
    inten = inten.dropna()
    logv = np.log2(inten.clip(lower=1.0))
    qn = quantile_normalize(logv)

    p2s, ainfo = probe_to_symbol(read_gpl_annot(ann))
    expr, scale = microarray_to_genes(qn[sel["gsm"].tolist()], p2s,
                                      log_note="log2 of raw Illumina intensities, quantile-normalised across all 32 arrays")

    samples = pd.DataFrame({
        "sample_id": sel["gsm"].values,
        "label": sel["label"].values,
        "sex": sel["ch_sex"].map(norm_sex).values,
        "age": pd.to_numeric(sel["ch_age"]).values,
        "pair_id": "",
        "original_group": sel["title"].values,
    })
    m = {
        "dataset_id": GSE,
        "accession": GSE,
        "title": "Transcriptomic analysis reveals abnormal repair and remodeling in survivors of critical "
                 "illness with sustained muscle weakness",
        "contrast": "ICU-acquired weakness survivors at month 6 post-ICU (case) vs healthy controls (control), unpaired",
        "endpoint_category": "disease_related_weakness",
        "case_definition": "sample title 'Subject N: ICUAW Month 6 post-ICU' (sustained ICU-acquired weakness)",
        "control_definition": "sample title 'Subject N: Healthy control'",
        "muscle": "vastus lateralis",
        "muscle_evidence": {
            "quote": "Total RNA was extracted from approximately 200mg of quadriceps muscle (vastus lateralis) tissue",
            "field": "GEO Series overall design; every sample source name is 'Vastus lateralis muscle'",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE78929",
            "paper_quote": "We analyzed 32 vastus lateralis muscle tissue samples from 14 ICUAW patients",
            "paper_url": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4944143/fullTextXML",
        },
        "platform": "GPL10558 Illumina HumanHT-12 V4.0 expression beadchip",
        "value_scale": scale,
        "paired": False,
        "pmid": "27411715",
        "source_urls": [sm_url, raw_url, ann_url],
        "sha256": {sm.name: sha256(sm), rawf.name: sha256(rawf), ann.name: sha256(ann)},
        "notes": "Series-matrix values are mixed-model residuals (age/sex corrected) and were NOT used; "
                 "expression rebuilt from the deposited raw intensities: log2(max(x,1)), quantile "
                 "normalisation across all 32 arrays (label-agnostic, no background correction since "
                 "control-probe intensities are not deposited), then subset to the 18 selected samples. "
                 f"Probe->HGNC mapping via GPL10558 annot Gene ID (fallback approved symbol): {ainfo}; "
                 "probes mapping to several genes dropped; duplicate symbols mean-collapsed. "
                 "Controls are younger on average (22-48 y) than the ICUAW patients (23-66 y).",
    }
    write_outputs(out, expr, samples, m, "microarray_log2")


if __name__ == "__main__":
    main()
