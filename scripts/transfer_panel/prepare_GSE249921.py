"""Prepare GSE249921 ("Skeletal Muscle Transcriptome of Young and Old Humans and Response to Training").

Source: GEO GSE249921 (Lanza lab, Mayo Clinic; PMID 38934509, PMC11524792), Illumina NovaSeq 6000
(GPL24676); supplementary GSE249921_20231208-For-GEO-Raw-Counts.tsv.gz (raw gene counts,
row key "ENSG@SYMBOL@start@end") and the series matrix for metadata.

Inclusion checks:
  - Homo sapiens, bulk muscle biopsy, RNA-seq with gene-level raw counts.
  - Muscle: GEO only states "Skeletal muscle". The linked publication (PMID 38934509) states
    "Vastus lateralis biopsies were performed at rest and 3 and 48 h after a single bout of
    resistance exercise" (abstract) and "a pre-exercise percutaneous muscle biopsy of the
    vastus lateralis muscle was performed" (methods, PMC11524792).
  - Healthy: publication describes "healthy older adults"; 30 young (20-35 y) and 50 older
    (65-85 y) enrolled, with medication exclusion criteria.

Contrast (ageing): resting (pre-exercise) biopsies only. case = "age: older" with
"training time_point: rest", control = "age: young" with "training time_point: rest".
3 h and 48 h post-exercise samples are excluded. Sex from GEO characteristic "Sex".
"""
from __future__ import annotations

import pandas as pd

from _ageing_common import (collapse, download, geo_series_base, hgnc_tables, out_dirs,
                            parse_series_matrix, sha256, write_outputs)

ID = "GSE249921"


def main() -> None:
    """Build the older (case) vs young (control) dataset from resting (pre-exercise) biopsies only, unpaired.

    Count rows are Ensembl IDs (any '@' suffix and version removed) summed per HGNC symbol.
    """
    out, raw = out_dirs(ID)
    base = geo_series_base(ID)
    urls = {
        "series_matrix": f"{base}/matrix/{ID}_series_matrix.txt.gz",
        "counts": f"{base}/suppl/{ID}_20231208-For-GEO-Raw-Counts.tsv.gz",
    }
    files = {k: download(u, raw / u.rsplit("/", 1)[1]) for k, u in urls.items()}

    sm, series, _ = parse_series_matrix(files["series_matrix"])
    sel = sm[sm["ch_training time_point"] == "rest"].copy()
    sel["label"] = sel["ch_age"].map({"older": "case", "young": "control"})
    assert sel["label"].notna().all()

    counts = pd.read_csv(files["counts"], sep="\t", index_col=0)
    missing = set(sel["title"]) - set(counts.columns)
    assert not missing, f"rest samples without counts: {missing}"
    counts = counts[list(sel["title"])]
    counts.columns = list(sel["gsm"])

    ens_map, _, _, _ = hgnc_tables()
    ens = counts.index.str.split("@").str[0].str.replace(r"\.\d+$", "", regex=True)
    sym = pd.Series([ens_map.get(e) for e in ens], index=counts.index)
    expr = collapse(counts, sym, "sum")

    samples = pd.DataFrame({
        "sample_id": sel["gsm"], "label": sel["label"],
        "sex": sel["ch_sex"].str.lower(), "age": "", "pair_id": "",
        "original_group": "age: " + sel["ch_age"] + "; time_point: " + sel["ch_training time_point"],
    })
    meta = {
        "dataset_id": ID, "accession": ID, "title": series["title"][0],
        "contrast": "older (65-85 y) vs young (20-35 y) healthy adults, resting pre-exercise biopsies",
        "endpoint_category": "ageing",
        "case_definition": "GEO 'age: older' and 'training time_point: rest'",
        "control_definition": "GEO 'age: young' and 'training time_point: rest'",
        "muscle": "vastus lateralis",
        "muscle_evidence": {"quote": "Vastus lateralis biopsies were performed at rest and 3 and 48 h after a single bout of resistance exercise.",
                            "source": "PMID 38934509 abstract; methods in https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:38934509 / NCBI efetch db=pmc id=11524792 ('a pre-exercise percutaneous muscle biopsy of the vastus lateralis muscle was performed')"},
        "assay": "rnaseq_counts", "platform": "GPL24676 Illumina NovaSeq 6000",
        "value_scale": "raw integer read counts (Ensembl gene level, summed per HGNC symbol)",
        "paired": False, "pmid": "38934509",
        "source_urls": list(urls.values()),
        "sha256": {p.name: sha256(p) for p in files.values()},
        "notes": ("GEO does not name the muscle; vastus lateralis verified from the linked publication. "
                  "Only resting samples used; post-exercise excluded. Per-sample age not deposited. Sex taken from GEO; a label-agnostic XIST/chrY check agreed for 79/80 samples, the exception being GSM7966954 (GEO male, expression female-like) - kept as GEO states."),
    }
    write_outputs(ID, expr, samples, meta, integer=True)


if __name__ == "__main__":
    main()
