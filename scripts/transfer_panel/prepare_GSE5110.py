"""Prepare GSE5110 for the transfer panel.

Source: GEO GSE5110 (Urso et al. 2006, PMID 16763108), "48h Immobilization in human".
Affymetrix HG-U133 Plus 2.0 (GPL570), MAS5 signal from the series matrix (log2(x+1) applied),
probe -> symbol from GPL570 annot.gz.

Inclusion checks
- Human (five men, 20.4 y), bulk muscle biopsy tissue.
- Muscle: GEO sample description "Biopsies were taken from the vastus lateralis muscle of five men
  (20.4 + 0.5 years) before and after 48h immobilization."
- Assay: expression microarray series matrix + platform annotation.
- Contrast (fixed from metadata only): after 48 h knee immobilization ("treatment:immob", case)
  vs before ("treatment:control", control).
- Pairing: titles PHI-CTR-<n>UP-S2 / PHI-48h_Im-<n>UP-S2 with n = 1..5 in both groups; pair_id = n
  (inferred from the title index; GEO gives no explicit subject field).
"""
from __future__ import annotations

import _disuse_common as C

GSE = "GSE5110"
GPL = "GPL570"


def main() -> None:
    """Build the paired immobilization dataset: 48 h knee immobilization (case) vs control biopsy, men only.

    pair_id is inferred from the subject index in the sample title, so the pairing is an assumption.
    """
    out, raw = C.out_dirs(GSE)
    meta_df, meta_path, meta_url = C.fetch_gsm_meta(GSE, raw)
    sm_url = C.series_matrix_url(GSE)
    sm = C.download(sm_url, raw / f"{GSE}_series_matrix.txt.gz")
    an_url = C.gpl_annot_url(GPL)
    an = C.download(an_url, raw / f"{GPL}.annot.gz")

    m = meta_df.copy()
    assert m["description"].str.contains("vastus lateralis muscle of five men").all()
    trt = m["ch_treatment"].str.rstrip(";").str.strip()
    m["label"] = trt.map({"immob": "case", "control": "control"})
    assert m["label"].notna().all()
    m["sex"] = "male"
    m["age"] = ""
    m["pair_id"] = "S" + m["title"].str.extract(r"-(\d)UP-")[0]
    assert m["pair_id"].notna().all()
    m["original_group"] = "treatment=" + trt + "; title=" + m["title"]
    m["sample_id"] = m["gsm"]
    ok = m.groupby("pair_id")["label"].transform(lambda s: sorted(s) == ["case", "control"])
    m = m[ok]

    expr = C.read_series_matrix(sm)
    genes, scale = C.microarray_to_genes(expr[m["sample_id"]], C.read_gpl_annot(an))

    meta = {
        "title": "48h Immobilization in human",
        "contrast": "48 h knee immobilization (case) vs pre-immobilization (control), paired (inferred)",
        "endpoint_category": "disuse_immobilization",
        "case_definition": "vastus lateralis biopsy after 48 h of knee immobilization",
        "control_definition": "vastus lateralis biopsy before immobilization",
        "muscle": "vastus lateralis",
        "muscle_evidence": {"quote": "Biopsies were taken from the vastus lateralis muscle of five men (20.4 + 0.5 years) "
                                     "before and after 48h immobilization.",
                            "field": "GEO Sample description (all 10 samples)",
                            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE5110"},
        "assay": "microarray_log2",
        "platform": "GPL570 Affymetrix Human Genome U133 Plus 2.0",
        "value_scale": scale + " (MAS5)",
        "paired": True,
        "pmid": "16763108",
        "source_urls": [meta_url, sm_url, an_url],
        "sha256": {p.name: C.sha256(p) for p in (meta_path, sm, an)},
        "notes": "Men only (n=5 pairs, minimum allowed). pair_id inferred from the subject index in the sample "
                 "title (no explicit subject field); treat pairing as an assumption. Very short disuse (48 h).",
    }
    C.write_outputs(GSE, genes, m, meta)


if __name__ == "__main__":
    main()
