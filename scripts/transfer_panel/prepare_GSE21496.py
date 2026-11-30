"""Prepare GSE21496 for the transfer panel.

Source: GEO GSE21496 (Reich et al. 2010, PMID 20798274), "Effects of 48h Lower Limb Unloading in
Human Skeletal Muscle" (unilateral lower limb suspension, ULLS). Affymetrix HG-U133 Plus 2.0
(GPL570), MAS5 signal from the series matrix (log2(x+1) applied), probe -> symbol from GPL570 annot.gz.

Inclusion checks
- Human (7 sedentary men, 22 y), bulk muscle biopsy tissue.
- Muscle: GEO characteristic "tissue: vastus lateralis" for every sample.
- Assay: expression microarray series matrix + platform annotation.
- Contrast (fixed from metadata only): 48 h unloading ("protocol: unloading", "time: 48 hour"; case)
  vs baseline ("protocol: control", "time: 0 hour"; control). 24 h reloading samples dropped.
- Pairing: sample titles are "<n>-Muscle_<condition>", each n (1..7) having exactly one sample
  per time point; pair_id = n (inferred from the title prefix, consistent with 7 subjects).
"""
from __future__ import annotations

import _disuse_common as C

GSE = "GSE21496"
GPL = "GPL570"


def main() -> None:
    """Build the paired unloading dataset: 48 h limb suspension (case) vs baseline (control), men only.

    pair_id is inferred from the subject number in the sample title; reloading samples are excluded.
    """
    out, raw = C.out_dirs(GSE)
    meta_df, meta_path, meta_url = C.fetch_gsm_meta(GSE, raw)
    sm_url = C.series_matrix_url(GSE)
    sm = C.download(sm_url, raw / f"{GSE}_series_matrix.txt.gz")
    an_url = C.gpl_annot_url(GPL)
    an = C.download(an_url, raw / f"{GPL}.annot.gz")

    m = meta_df.copy()
    assert (m["ch_tissue"] == "vastus lateralis").all()
    m = m[m["ch_protocol"].isin(["unloading", "control"])].copy()
    m["label"] = m["ch_protocol"].map({"unloading": "case", "control": "control"})
    m["sex"] = "male"
    m["age"] = ""
    m["pair_id"] = "S" + m["title"].str.extract(r"^(\d+)-Muscle")[0]
    assert m["pair_id"].notna().all()
    m["original_group"] = "protocol=" + m["ch_protocol"] + "; time=" + m["ch_time"]
    m["sample_id"] = m["gsm"]
    ok = m.groupby("pair_id")["label"].transform(lambda s: sorted(s) == ["case", "control"])
    m = m[ok]

    expr = C.read_series_matrix(sm)
    genes, scale = C.microarray_to_genes(expr[m["sample_id"]], C.read_gpl_annot(an))

    meta = {
        "title": "Effects of 48h Lower Limb Unloading in Human Skeletal Muscle",
        "contrast": "48 h unilateral lower limb suspension (case) vs baseline (control), paired",
        "endpoint_category": "disuse_unloading",
        "case_definition": "left vastus lateralis biopsy immediately after 48 h unilateral lower limb unloading",
        "control_definition": "left vastus lateralis biopsy at baseline (0 h), same subject",
        "muscle": "vastus lateralis",
        "muscle_evidence": {"quote": "Biopsies were taken of the left vastus lateralis of healthy, sedentary men (N = 7) "
                                     "at baseline, immediately following 48h UL and 24h RL.",
                            "field": "GEO Series overall design; also Sample characteristic 'tissue: vastus lateralis'",
                            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE21496"},
        "assay": "microarray_log2",
        "platform": "GPL570 Affymetrix Human Genome U133 Plus 2.0",
        "value_scale": scale + " (MAS5 global scaling)",
        "paired": True,
        "pmid": "20798274",
        "source_urls": [meta_url, sm_url, an_url],
        "sha256": {p.name: C.sha256(p) for p in (meta_path, sm, an)},
        "notes": "Men only (sex taken from the GEO series summary: 'sedentary men (n = 7)'). Reloading (24 h RL) "
                 "samples excluded. pair_id inferred from the subject number prefix of the sample title. "
                 "Short (48 h) disuse; no measurable atrophy expected at this time point.",
    }
    C.write_outputs(GSE, genes, m, meta)


if __name__ == "__main__":
    main()
