"""Prepare GSE14901 for the transfer panel.

Source: GEO GSE14901 (Abadi et al. 2009, PMID 19654872), "Limb immobilization induces a
coordinate down-regulation of mitochondrial and other metabolic pathways in men and women".
Affymetrix HG-U133 Plus 2.0 (GPL570); per-sample values from the GEO series matrix,
probe -> symbol from the GPL570 annot.gz.

Inclusion checks
- Human, bulk muscle biopsy tissue.
- Muscle: GEO source name of every sample is "vastus lateralis, <time>".
- Assay: expression microarray, series matrix (MAS5 signal; log2 applied if non-log).
- Contrast (fixed from metadata only): 14 days of unilateral leg immobilization (CAST14D, case)
  vs pre-cast baseline (PRECAST, control); 48 h samples (CAST02D) dropped. Paired by subject
  code Dxx in the sample title. Both sexes kept.
"""
from __future__ import annotations

import re

import pandas as pd

import _disuse_common as C

GSE = "GSE14901"
GPL = "GPL570"


def main() -> None:
    """Build the paired leg-immobilization dataset: 14 days (case) vs baseline (control) vastus lateralis.

    The 48 h samples are excluded; pairs are matched on the subject suffix of the sample title.
    """
    out, raw = C.out_dirs(GSE)
    meta_df, meta_path, meta_url = C.fetch_gsm_meta(GSE, raw)
    sm_url = C.series_matrix_url(GSE)
    sm = C.download(sm_url, raw / f"{GSE}_series_matrix.txt.gz")
    an_url = C.gpl_annot_url(GPL)
    an = C.download(an_url, raw / f"{GPL}.annot.gz")

    m = meta_df.copy()
    assert m["source_name_ch1"].str.startswith("vastus lateralis").all()
    m = m[m["ch_time"].isin(["0", "14 days"])].copy()
    m["label"] = m["ch_time"].map({"14 days": "case", "0": "control"})
    m["sex"] = m["ch_gender"].str.lower()
    m["pair_id"] = m["title"].str.extract(r"_(D\d+)$")[0]
    assert m["pair_id"].notna().all()
    m["original_group"] = "condition=" + m["ch_condition"] + "; time=" + m["ch_time"]
    m["sample_id"] = m["gsm"]
    m["age"] = ""
    # keep complete pairs only
    ok = m.groupby("pair_id")["label"].transform(lambda s: set(s) == {"case", "control"})
    m = m[ok]

    expr = C.read_series_matrix(sm)
    probe2sym = C.read_gpl_annot(an)
    genes, scale = C.microarray_to_genes(expr[m["sample_id"]], probe2sym)

    meta = {
        "title": "Limb immobilization induces a coordinate down-regulation of mitochondrial and other "
                 "metabolic pathways in men and women",
        "contrast": "14 days unilateral leg immobilization (case) vs pre-immobilization baseline (control), paired",
        "endpoint_category": "disuse_immobilization",
        "case_definition": "vastus lateralis biopsy after 14 days of knee-brace leg immobilization (CAST14D)",
        "control_definition": "vastus lateralis biopsy before immobilization (PRECAST, time 0) in the same subject",
        "muscle": "vastus lateralis",
        "muscle_evidence": {"quote": "vastus lateralis, 14 days", "field": "GEO Sample source name (e.g. GSM373148)",
                            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE14901"},
        "assay": "microarray_log2",
        "platform": "GPL570 Affymetrix Human Genome U133 Plus 2.0",
        "value_scale": scale,
        "paired": True,
        "pmid": "19654872",
        "source_urls": [meta_url, sm_url, an_url],
        "sha256": {p.name: C.sha256(p) for p in (meta_path, sm, an)},
        "notes": "48 h (CAST02D) samples excluded. Probes with multi-gene annotation ('///') dropped; "
                 "duplicate symbols mean-collapsed. Age per sample not given in GEO (young adults).",
    }
    C.write_outputs(GSE, genes, m, meta)


if __name__ == "__main__":
    main()
