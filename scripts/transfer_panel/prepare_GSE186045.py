"""Prepare GSE186045 for the transfer panel.

Source: GEO GSE186045 (PMID 35133080), "Muscle biopsy RNA-seq from 5 week bedrest study volunteers"
(35-day -6 degree head-down-tilt bed rest; Krainski et al. 2014 cohort). Illumina HiSeq 4000.
The authors deposited only TPM; gene-level raw counts are taken from the NCBI GEO RNA-seq
pipeline (GSE186045_raw_counts_GRCh38.p13_NCBI.tsv.gz, Entrez GeneID rows), mapped to HGNC symbols.

Inclusion checks
- Human, bulk muscle biopsy tissue.
- Muscle: GEO source name "muscle biopsy obtained from the midbelly of the right (pre) and left
  (post) vastus lateralis muscle" for every sample.
- Assay: RNA-seq raw integer counts (NCBI pipeline).
- Contrast (fixed from metadata only): post 5-week bed rest (case) vs pre-bed rest (control),
  paired by subject id, bed-rest-only arm (sample intervention "Control") only; the exercise
  countermeasure arm is excluded because exercise opposes the disuse stimulus.
"""
from __future__ import annotations

import pandas as pd

import _disuse_common as C

GSE = "GSE186045"


def main() -> None:
    """Build the paired bed-rest dataset: post 5-week bed rest (case) vs pre (control), no-countermeasure arm only.

    The arm is read from the post sample's intervention field and applied to the subject's pre sample.
    """
    out, raw = C.out_dirs(GSE)
    meta_df, meta_path, meta_url = C.fetch_gsm_meta(GSE, raw)
    c_url = C.NCBI_RAW_COUNTS.format(acc=GSE)
    cp = C.download(c_url, raw / f"{GSE}_raw_counts_GRCh38.p13_NCBI.tsv.gz")

    m = meta_df.copy()
    assert m["source_name_ch1"].str.contains("vastus lateralis").all()
    arm = m[m["ch_sample regimen"] == "post 5 week bedrest"].set_index("ch_subject id")["ch_sample intervention"]
    m["arm"] = m["ch_subject id"].map(arm)
    m = m[m["arm"] == "Control"].copy()
    m["label"] = m["ch_sample regimen"].map({"post 5 week bedrest": "case", "pre-bedrest": "control"})
    assert m["label"].notna().all()
    m["sex"] = m["ch_sex"].str.lower()
    m["age"] = pd.to_numeric(m["ch_subject age at sample biopsy"])
    m["pair_id"] = m["ch_subject id"]
    m["original_group"] = "regimen=" + m["ch_sample regimen"] + "; arm=BR-CON (bed rest only)"
    m["sample_id"] = m["gsm"]
    ok = m.groupby("pair_id")["label"].transform(lambda s: sorted(s) == ["case", "control"])
    m = m[ok]

    counts = pd.read_csv(cp, sep="\t", index_col=0)
    counts = counts[m["sample_id"]]
    genes, info = C.counts_to_symbols(counts, "entrez")

    meta = {
        "title": "Muscle biopsy RNA-seq from 5 week bedrest study volunteers",
        "contrast": "post 35-day head-down-tilt bed rest (case) vs pre bed rest (control), paired, bed-rest-only arm",
        "endpoint_category": "disuse_bed_rest",
        "case_definition": "vastus lateralis biopsy (left leg) after 5 weeks of bed rest without exercise countermeasure",
        "control_definition": "vastus lateralis biopsy (right leg) before bed rest in the same subject",
        "muscle": "vastus lateralis",
        "muscle_evidence": {"quote": "muscle biopsy obtained from the midbelly of the right (pre) and left (post) "
                                     "vastus lateralis muscle",
                            "field": "GEO Sample source name (all 26 samples)",
                            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186045"},
        "assay": "rnaseq_counts",
        "platform": "GPL20301 Illumina HiSeq 4000; NCBI GEO uniform pipeline counts (GRCh38.p13)",
        "value_scale": "raw integer read counts",
        "paired": True,
        "pmid": "35133080",
        "source_urls": [meta_url, c_url],
        "sha256": {p.name: C.sha256(p) for p in (meta_path, cp)},
        "notes": "Exercise countermeasure arm (BR-EX) excluded. Arm assignment read from the post-bed-rest "
                 "sample's 'sample intervention' field (pre samples are 'Not applicable'). Age = age at biopsy. "
                 f"Entrez->HGNC mapping: {info}. Pre and post biopsies come from contralateral legs.",
    }
    C.write_outputs(GSE, genes, m, meta)


if __name__ == "__main__":
    main()
