"""Prepare GSE224900 for the transfer panel.

Source: GEO GSE224900 (PMID 37486024), "Influence of metformin treatment during five days of bed
rest and recovery in older adults". Illumina NovaSeq RNA-seq of vastus lateralis biopsies.
Gene-level raw counts from the author-deposited supplementary files GSE224900_19565R_counts.txt.gz
and GSE224900_20063R_counts.txt.gz (Ensembl gene ID rows, columns = HCI library IDs that prefix the
GEO sample titles), mapped to HGNC symbols. The NCBI-pipeline count table was not used because it
lacks 11 of the 113 samples (including one selected placebo sample).

Inclusion checks
- Human (>60 y), bulk muscle biopsy tissue.
- Muscle: GEO characteristic "tissue: Vastus Lateralis Muscle" for every sample.
- Assay: RNA-seq raw integer counts.
- Contrast (fixed from metadata only): PLACEBO arm only; "Post 5d bed rest" fasted biopsy
  (POSTbc, case) vs "Pre bed rest" fasted biopsy (PREbc, control). Post-clamp biopsies,
  the "After 2 weeks of treatment" (Day1) and "7d recovery" time points, and the metformin arm
  are excluded.
- Pairing: GEO gives no subject ID. Samples of each sequencing batch (19565R / 20063R) are
  deposited in consecutive blocks per participant (PREbc, PREac, Day1, POSTbc, [POSTac], 7d)
  with constant age and sex; a new participant starts at every PREbc sample. pair_id is this
  inferred block, checked for constant age/sex/treatment within the block.
"""
from __future__ import annotations

import pandas as pd

import _disuse_common as C

GSE = "GSE224900"


def main() -> None:
    """Build the paired placebo-arm bed-rest dataset: post 5 days (case) vs pre (control), from two count batches.

    GEO has no subject ID, so pair_id is inferred from consecutive sample blocks starting at each 'PREbc' sample
    (checked for constant age/sex/treatment).
    """
    out, raw = C.out_dirs(GSE)
    meta_df, meta_path, meta_url = C.fetch_gsm_meta(GSE, raw)
    c_urls, cps = [], []
    for b in ("19565R", "20063R"):
        fn = f"{GSE}_{b}_counts.txt.gz"
        c_urls.append(C.suppl_url(GSE, fn))
        cps.append(C.download(c_urls[-1], raw / fn))

    m = meta_df.copy()
    assert (m["ch_tissue"] == "Vastus Lateralis Muscle").all()
    tt = m["title"].str.extract(r"^(\d+)X(\d+) (\S+)$")
    m["batch"], m["xnum"], m["code"] = tt[0], tt[1].astype(int), tt[2]
    m = m.sort_values(["batch", "xnum"]).reset_index(drop=True)
    # infer participant blocks
    pid, k = [], 0
    for _, r in m.iterrows():
        if r["code"].startswith("PREbc"):
            k += 1
        pid.append(f"{r['batch']}_P{k:02d}")
    m["pair_id"] = pid
    chk = m.groupby("pair_id")[["ch_age", "ch_sex", "ch_treatment"]].nunique()
    assert (chk == 1).all().all(), chk
    m = m[m["ch_treatment"] == "Placebo"]
    m = m[m["ch_time"].isin(["Pre bed rest", "Post 5d bed rest"])].copy()
    m["label"] = m["ch_time"].map({"Post 5d bed rest": "case", "Pre bed rest": "control"})
    m["sex"] = m["ch_sex"].map({"M": "male", "F": "female"})
    assert m["sex"].notna().all()
    m["age"] = pd.to_numeric(m["ch_age"])
    m["original_group"] = "time=" + m["ch_time"] + "; treatment=" + m["ch_treatment"] + "; title=" + m["title"]
    m["sample_id"] = m["gsm"]
    ok = m.groupby("pair_id")["label"].transform(lambda s: sorted(s) == ["case", "control"])
    m = m[ok]

    counts = pd.concat([pd.read_csv(p, sep="\t", index_col=0) for p in cps], axis=1)
    lib = m["title"].str.split(" ").str[0]
    counts = counts[lib.tolist()]
    assert ((counts.values % 1) == 0).all()
    counts.columns = m["sample_id"].tolist()
    genes, info = C.counts_to_symbols(counts, "ensembl")

    meta = {
        "title": "Influence of metformin treatment during five days of bed rest and recovery in older adults",
        "contrast": "post 5-day bed rest (case) vs pre bed rest (control), fasted pre-clamp biopsies, placebo arm, paired",
        "endpoint_category": "disuse_bed_rest",
        "case_definition": "vastus lateralis biopsy (fasted, before insulin clamp) after 5 days of bed rest, placebo arm",
        "control_definition": "vastus lateralis biopsy (fasted, before insulin clamp) labelled 'Pre bed rest', same participant",
        "muscle": "vastus lateralis",
        "muscle_evidence": {"quote": "tissue: Vastus Lateralis Muscle",
                            "field": "GEO Sample characteristics (all 113 samples)",
                            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224900",
                            "series_quote": "older adult (>60 yr) skeletal muscle vastus lateralis muscle biopsy samples"},
        "assay": "rnaseq_counts",
        "platform": "GPL24676 Illumina NovaSeq 6000; author-deposited gene counts (Ensembl IDs)",
        "value_scale": "raw integer read counts",
        "paired": True,
        "pmid": "37486024",
        "source_urls": [meta_url] + c_urls,
        "sha256": {p.name: C.sha256(p) for p in [meta_path] + cps},
        "notes": "Placebo arm only. Control = GEO time 'Pre bed rest' (PREbc), which precedes the 2-week placebo "
                 "lead-in; the 'After 2 weeks of treatment' (Day1) biopsy was not used. pair_id inferred from "
                 "consecutive sample blocks (no subject ID in GEO), verified constant age/sex/treatment. Two "
                 f"sequencing batches (19565R, 20063R) are mixed. Ensembl->HGNC mapping: {info}.",
    }
    C.write_outputs(GSE, genes, m, meta)


if __name__ == "__main__":
    main()
