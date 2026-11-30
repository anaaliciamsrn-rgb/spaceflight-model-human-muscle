"""Prepare GSE97084 (Robinson et al. 2017, exercise training in young and old) for the transfer panel.

Source: GEO GSE97084 (PMID 28273480), Illumina HiSeq 2000 (GPL11154); supplementary raw gene
counts GSE97084_GeneCount_raw.tsv.gz and GSE97084_GeneCount_raw_2.tsv.gz (Ensembl gene IDs,
MAP-RSeq, hg19) and the series matrix for metadata.

Inclusion checks:
  - Homo sapiens, bulk muscle biopsy, RNA-seq with gene-level raw counts.
  - Muscle: GEO source name "vastus lateralis muscle biopsy" for every sample.
  - Participants: young (18-30 y) or older (65-80 y), sedentary, free of cardiovascular and
    metabolic disease (series overall design).

Contrast (ageing): BASELINE only. case = "age: Old" with "biopsy timepoint: PreTraining",
control = "age: Young" with "biopsy timepoint: PreTraining"; all three training arms pooled at
baseline (training had not started). Post-training samples are excluded.

Sex: GEO/BioSample record no per-sample sex (the design states groups were approximately
balanced for sex). Chromosomal sex is inferred from XIST vs chrY gene expression
(label-agnostic; see _ageing_common.infer_sex) and the call is left empty if not clear-cut.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from _ageing_common import (collapse, download, geo_series_base, hgnc_tables, infer_sex, out_dirs,
                            parse_series_matrix, sha256, strip_version, write_outputs)

ID = "GSE97084"


def main() -> None:
    """Build the old (case) vs young (control) dataset from pre-training biopsies, unpaired, from two count files.

    Sex is inferred from XIST vs chrY on log2 CPM (infer_sex) and saved to raw/sex_inference.csv.
    """
    out, raw = out_dirs(ID)
    base = geo_series_base(ID)
    urls = {
        "series_matrix": f"{base}/matrix/{ID}_series_matrix.txt.gz",
        "counts1": f"{base}/suppl/{ID}_GeneCount_raw.tsv.gz",
        "counts2": f"{base}/suppl/{ID}_GeneCount_raw_2.tsv.gz",
    }
    files = {k: download(u, raw / u.rsplit("/", 1)[1]) for k, u in urls.items()}

    sm, series, _ = parse_series_matrix(files["series_matrix"])
    assert (sm["source_name_ch1"].str.lower() == "vastus lateralis muscle biopsy").all()
    sel = sm[sm["ch_biopsy timepoint"] == "PreTraining"].copy()
    sel["label"] = sel["ch_age"].map({"Old": "case", "Young": "control"})
    assert sel["label"].notna().all()
    sel["key"] = sel["title"].str.split(" ").str[0].str.upper()
    assert sel["key"].is_unique

    parts = []
    for k in ("counts1", "counts2"):
        c = pd.read_csv(files[k], sep="\t", index_col="GeneID")
        c = c[[col for col in c.columns if col.endswith("_GeneCount")]]
        c.columns = [col[2:].split("-")[0].upper() for col in c.columns]
        parts.append(c)
    counts = pd.concat(parts, axis=1)
    assert counts.columns.is_unique
    missing = set(sel["key"]) - set(counts.columns)
    assert not missing, f"baseline samples without counts: {missing}"
    counts = counts[list(sel["key"])]
    counts.columns = list(sel["gsm"])

    ens_map, _, _, _ = hgnc_tables()
    sym = pd.Series(counts.index.map(lambda x: ens_map.get(strip_version(x))), index=counts.index)
    expr = collapse(counts, sym, "sum")

    logcpm = np.log2(expr / expr.sum(axis=0) * 1e6 + 1)
    sex, sex_tbl = infer_sex(logcpm)
    sex_tbl.to_csv(raw / "sex_inference.csv")

    samples = pd.DataFrame({
        "sample_id": sel["gsm"].values, "label": sel["label"].values, "sex": sex[sel["gsm"]].values,
        "age": "", "pair_id": "",
        "original_group": ("age: " + sel["ch_age"] + "; " + sel["ch_exercise type"] + "; "
                           + sel["ch_biopsy timepoint"]).values,
    })
    meta = {
        "dataset_id": ID, "accession": ID, "title": series["title"][0],
        "contrast": "older (65-80 y) vs young (18-30 y) sedentary healthy adults at baseline (pre-training)",
        "endpoint_category": "ageing",
        "case_definition": "GEO 'age: Old' and 'biopsy timepoint: PreTraining'",
        "control_definition": "GEO 'age: Young' and 'biopsy timepoint: PreTraining'",
        "muscle": "vastus lateralis",
        "muscle_evidence": {"quote": "vastus lateralis muscle biopsy",
                            "source": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE97084 (sample source name, all samples)"},
        "assay": "rnaseq_counts", "platform": "GPL11154 Illumina HiSeq 2000",
        "value_scale": "raw integer read counts (Ensembl gene level, summed per HGNC symbol)",
        "paired": False, "pmid": "28273480",
        "source_urls": list(urls.values()),
        "sha256": {p.name: sha256(p) for p in files.values()},
        "sex_source": ("inferred from expression (XIST vs chrY genes "
                       f"{sex_tbl.attrs.get('y_genes')}; clear gap: {sex_tbl.attrs.get('clear_gap')}); "
                       "GEO and BioSample have no sex field"),
        "notes": ("Baseline biopsies of all three training arms (HIIT, resistance, combined) pooled; "
                  "post-training excluded. Per-sample age not deposited (groups 18-30 y and 65-80 y)."),
    }
    write_outputs(ID, expr, samples, meta, integer=True)


if __name__ == "__main__":
    main()
