"""Prepare GSE175495 (Trim et al. 2021, ageing in adipose tissue and skeletal muscle) for the transfer panel.

Source: GEO GSE175495 (PMID 33895996), Illumina HiSeq 4000 (GPL20301); supplementary
GSE175495_Muscle_simple_counts.txt.gz (featureCounts-style raw counts per gene symbol, HISAT2 /
GRCh38) and the series matrix for metadata.

Inclusion checks:
  - Homo sapiens, bulk muscle biopsy (whole tissue), RNA-seq with gene-level raw counts.
  - Muscle: GEO characteristic "tissue: Vastus lateralis skeletal muscle, dominant leg" for all
    24 muscle samples; adipose samples are excluded.
  - Healthy: "sample type: Untreated, rested healthy human sample"; series summary:
    12 young (20-35 years old) and 12 older (60-85 years old) participants.

Contrast (ageing): case = "age: Old", control = "age: Young" (skeletal muscle samples only).
Sex: series overall design "healthy, active younger and older men" -> all male.
Counts are indexed by gene symbol; symbols are mapped to HGNC approved symbols (unique
previous/alias symbols rescued), unmapped rows dropped, duplicates summed.
"""
from __future__ import annotations

import pandas as pd

from _ageing_common import (collapse, download, geo_series_base, hgnc_tables, out_dirs,
                            parse_series_matrix, sha256, symbols_to_hgnc, write_outputs)

ID = "GSE175495"


def main() -> None:
    """Build the old (case) vs young (control) men vastus lateralis dataset, unpaired, from a symbol-indexed count file.

    Adipose samples are excluded; sex is set to male for all samples (series overall design).
    """
    out, raw = out_dirs(ID)
    base = geo_series_base(ID)
    urls = {
        "series_matrix": f"{base}/matrix/{ID}_series_matrix.txt.gz",
        "counts": f"{base}/suppl/{ID}_Muscle_simple_counts.txt.gz",
    }
    files = {k: download(u, raw / u.rsplit("/", 1)[1]) for k, u in urls.items()}

    sm, series, _ = parse_series_matrix(files["series_matrix"])
    design = " ".join(series.get("overall_design", []))
    assert "men" in design
    sel = sm[sm["ch_tissue"].str.lower().str.startswith("vastus lateralis")].copy()
    assert len(sel) == 24
    sel["label"] = sel["ch_age"].map({"Old": "case", "Young": "control"})
    assert sel["label"].notna().all()

    # file uses bare carriage returns as line terminators
    import gzip
    from io import StringIO
    with gzip.open(files["counts"], "rb") as fh:
        text = fh.read().decode("utf-8").replace("\r\n", "\n").replace("\r", "\n")
    counts = pd.read_csv(StringIO(text), sep="\t", index_col=0)
    colmap = {}
    for col in counts.columns:
        stem = col.rsplit("/", 1)[-1].removesuffix(".bam")
        hits = [g for g, t in zip(sel["gsm"], sel["title"]) if stem.startswith(t + "_")]
        if len(hits) == 1:
            colmap[col] = hits[0]
    assert len(colmap) == 24 and set(colmap.values()) == set(sel["gsm"])
    counts = counts[list(colmap)].rename(columns=colmap)[list(sel["gsm"])]

    _, _, approved, synonym = hgnc_tables()
    sym = symbols_to_hgnc(pd.Series(counts.index, index=counts.index), approved, synonym)
    expr = collapse(counts, sym, "sum")

    samples = pd.DataFrame({
        "sample_id": sel["gsm"], "label": sel["label"], "sex": "male", "age": "", "pair_id": "",
        "original_group": "age: " + sel["ch_age"],
    })
    meta = {
        "dataset_id": ID, "accession": ID, "title": series["title"][0],
        "contrast": "older (60-85 y) vs young (20-35 y) healthy active men, skeletal muscle only",
        "endpoint_category": "ageing",
        "case_definition": "GEO 'age: Old' (60-85 y), vastus lateralis samples",
        "control_definition": "GEO 'age: Young' (20-35 y), vastus lateralis samples",
        "muscle": "vastus lateralis",
        "muscle_evidence": {"quote": "tissue: Vastus lateralis skeletal muscle, dominant leg",
                            "source": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175495 (sample characteristics, 24 muscle samples)"},
        "assay": "rnaseq_counts", "platform": "GPL20301 Illumina HiSeq 4000",
        "value_scale": "raw integer read counts per gene symbol (summed per HGNC symbol)",
        "paired": False, "pmid": "33895996",
        "source_urls": list(urls.values()),
        "sha256": {p.name: sha256(p) for p in files.values()},
        "notes": ("All men (series overall design). Per-sample age not deposited. Adipose samples excluded. "
                  "Count file is symbol-indexed; mapped to HGNC approved symbols."),
    }
    write_outputs(ID, expr, samples, meta, integer=True)


if __name__ == "__main__":
    main()
