"""Prepare GSE113165 for the transfer panel.

Source: GEO GSE113165 (Reidy/Drummond lab; PMIDs 30605403, 30763167), "Using RNA sequencing to
examine age-dependent skeletal muscle transcriptome response to bed rest-induced atrophy".
Illumina HiSeq 2500 RNA-seq. Gene-level raw counts from the NCBI GEO RNA-seq pipeline
(GSE113165_raw_counts_GRCh38.p13_NCBI.tsv.gz, Entrez GeneID rows), mapped to HGNC symbols.

Inclusion checks
- Human, bulk muscle biopsy tissue.
- Muscle: GEO characteristic "tissue: vastus lateralis muscle" for every sample.
- Assay: RNA-seq raw integer counts.
- Contrast (fixed from metadata only): post 5 days of bed rest (case) vs pre bed rest (control),
  paired by subject, all subjects (young 18-28 y and old 60-79 y; both sexes).
"""
from __future__ import annotations

import pandas as pd

import _disuse_common as C

GSE = "GSE113165"


def main() -> None:
    """Build the paired bed-rest dataset: post (case) vs pre (control) vastus lateralis, young + old.

    Uses NCBI-pipeline raw counts (Entrez IDs); subjects lacking exactly one pre and one post sample are dropped.
    """
    out, raw = C.out_dirs(GSE)
    meta_df, meta_path, meta_url = C.fetch_gsm_meta(GSE, raw)
    c_url = C.NCBI_RAW_COUNTS.format(acc=GSE)
    cp = C.download(c_url, raw / f"{GSE}_raw_counts_GRCh38.p13_NCBI.tsv.gz")

    m = meta_df.copy()
    assert (m["ch_tissue"] == "vastus lateralis muscle").all()
    m["label"] = m["ch_time"].map({"post bed rest": "case", "pre bed rest": "control"})
    assert m["label"].notna().all()
    m["sex"] = m["ch_sex"].str.lower().map({"male": "male", "female": "female"})
    assert m["sex"].notna().all()
    m["pair_id"] = "S" + m["ch_subject"]
    m["age"] = ""
    m["original_group"] = "time=" + m["ch_time"] + "; age=" + m["ch_age"]
    m["sample_id"] = m["gsm"]
    ok = m.groupby("pair_id")["label"].transform(lambda s: sorted(s) == ["case", "control"])
    m = m[ok]

    counts = pd.read_csv(cp, sep="\t", index_col=0)
    counts = counts[m["sample_id"]]
    genes, info = C.counts_to_symbols(counts, "entrez")

    meta = {
        "title": "Using RNA sequencing to examine age-dependent skeletal muscle transcriptome response to "
                 "bed rest-induced atrophy, and age independent disuse-induced insulin resistance",
        "contrast": "post 5-day bed rest (case) vs pre bed rest (control), paired, young + old adults",
        "endpoint_category": "disuse_bed_rest",
        "case_definition": "vastus lateralis biopsy after 5 days of bed rest",
        "control_definition": "vastus lateralis biopsy before bed rest in the same subject",
        "muscle": "vastus lateralis",
        "muscle_evidence": {"quote": "tissue: vastus lateralis muscle",
                            "field": "GEO Sample characteristics (all 56 samples)",
                            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113165",
                            "series_quote": "muscle biopsies obtained from the vastus lateralis of YOUNG (N=9) and "
                                            "OLD (N=18) men and women before and after five days of bed rest"},
        "assay": "rnaseq_counts",
        "platform": "GPL16791 Illumina HiSeq 2500; NCBI GEO uniform pipeline counts (GRCh38.p13)",
        "value_scale": "raw integer read counts",
        "paired": True,
        "pmid": "30605403; 30763167",
        "source_urls": [meta_url, c_url],
        "sha256": {p.name: C.sha256(p) for p in (meta_path, cp)},
        "notes": "Age group (young/old) kept in original_group; numeric age not deposited. "
                 f"Entrez->HGNC approved symbol mapping: {info}. Author-deposited GSE113165_counts.txt.gz "
                 "not used (NCBI-pipeline counts preferred for uniform gene IDs).",
    }
    C.write_outputs(GSE, genes, m, meta)


if __name__ == "__main__":
    main()
