"""Prepare GSE310858 for the transfer panel.

Source: GEO GSE310858 (PMID 42113967), "Different effects of 3-week disuse on the phenotype and gene
expression of the calf and thigh muscles" (21-day -6 degree head-down bed rest, 12 healthy men).
Gene-level raw counts from the author-deposited GSE310858_Read_counts.txt.gz (Ensembl IDs).

Inclusion checks
- Human, bulk muscle biopsy tissue.
- Muscle: ONLY samples with GEO characteristic "tissue: musculus vastus lateralis" are kept
  (soleus samples dropped).
- Assay: RNA-seq raw integer counts.
- Contrast (fixed from metadata only): vastus lateralis after bed rest ("time point: after
  treatment", 20-day head-down tilt bed rest; case) vs before ("before treatment"; control),
  paired by GEO "individual".
- Count-column -> GSM mapping: count columns are named "<individual>-<0|1>-<s|v>_S<k>", where
  0/1 = before/after and v = vastus lateralis (consistent with GEO titles "Vas before <i>" /
  "Vas after <i>"); the mapping is asserted to be one-to-one.
"""
from __future__ import annotations

import pandas as pd

import _disuse_common as C

GSE = "GSE310858"
COUNTS = f"{GSE}_Read_counts.txt.gz"


def main() -> None:
    """Build the paired bed-rest dataset: after (case) vs before (control) treatment, vastus lateralis only, men.

    Count columns are matched to samples through an '<individual>-<0|1>-v' key built from the GEO metadata.
    """
    out, raw = C.out_dirs(GSE)
    meta_df, meta_path, meta_url = C.fetch_gsm_meta(GSE, raw)
    c_url = C.suppl_url(GSE, COUNTS)
    cp = C.download(c_url, raw / COUNTS)

    m = meta_df.copy()
    m = m[m["ch_tissue"] == "musculus vastus lateralis"].copy()
    assert len(m) == 24
    m["label"] = m["ch_time point"].map({"after treatment": "case", "before treatment": "control"})
    assert m["label"].notna().all()
    m["sex"] = m["ch_sex"].str.lower()
    m["age"] = pd.to_numeric(m["ch_age"])
    m["pair_id"] = "P" + m["ch_individual"].str.zfill(2)
    m["original_group"] = ("tissue=" + m["ch_tissue"] + "; time point=" + m["ch_time point"]
                           + "; treatment=" + m["ch_treatment"])
    m["sample_id"] = m["gsm"]
    m["colkey"] = m["ch_individual"] + "-" + m["label"].map({"control": "0", "case": "1"}) + "-v"
    ok = m.groupby("pair_id")["label"].transform(lambda s: sorted(s) == ["case", "control"])
    m = m[ok]

    counts = pd.read_csv(cp, sep="\t", index_col=0)
    counts = counts.drop(columns=["gene_name", "gene_biotype"])
    key = counts.columns.str.split("_").str[0]
    colmap = dict(zip(key, counts.columns))
    assert len(colmap) == len(key)
    cols = [colmap[k] for k in m["colkey"]]
    counts = counts[cols]
    counts.columns = m["sample_id"].tolist()
    assert ((counts.values % 1) == 0).all()
    genes, info = C.counts_to_symbols(counts, "ensembl")

    meta = {
        "title": "Different effects of 3-week disuse on the phenotype and gene expression of the calf and thigh muscles",
        "contrast": "vastus lateralis after 20-21 days head-down bed rest (case) vs before bed rest (control), paired",
        "endpoint_category": "disuse_bed_rest",
        "case_definition": "m. vastus lateralis biopsy ~20 days after the start of 21-day head-down (-6 deg) bed rest",
        "control_definition": "m. vastus lateralis biopsy 14 days before bed rest in the same man",
        "muscle": "vastus lateralis",
        "muscle_evidence": {"quote": "tissue: musculus vastus lateralis",
                            "field": "GEO Sample characteristics (24 'Vas' samples kept; 24 soleus samples dropped)",
                            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE310858",
                            "series_quote": "Muscle biopsies were obtained ... from the middle part of m. vastus "
                                            "lateralis and m. soleus 14 days prior to and 20 days following the "
                                            "start of bed rest"},
        "assay": "rnaseq_counts",
        "platform": "GPL21697 (Illumina NextSeq 550); author-deposited gene counts (Ensembl IDs)",
        "value_scale": "raw integer read counts",
        "paired": True,
        "pmid": "42113967",
        "source_urls": [meta_url, c_url],
        "sha256": {p.name: C.sha256(p) for p in (meta_path, cp)},
        "notes": f"Men only (12 pairs). Soleus samples excluded. Ensembl->HGNC mapping: {info}.",
    }
    C.write_outputs(GSE, genes, m, meta)


if __name__ == "__main__":
    main()
