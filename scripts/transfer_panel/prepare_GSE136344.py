"""Prepare GSE136344 (chronological ageing and metabolic syndrome in men) for the transfer panel.

Source: GEO GSE136344 (PMID 33921590), Affymetrix Human Exon 1.0 ST, transcript-cluster level
(GPL5175); series matrix (RMA values exported by GeneSpring on the linear scale) and the GEO
platform data table for GPL5175 (gene_assignment column).

Inclusion checks:
  - Homo sapiens, bulk muscle biopsy, expression microarray with per-sample normalised values.
  - Muscle: GEO characteristic "tissue: vastus lateralis muscle" and source names
    "vastus lateralis, young" / "vastus lateralis, old" for every sample.

Contrast (ageing): case = healthy old men (source "vastus lateralis, old", disease state healthy,
age 71.8-74.4 y), control = healthy young men (source "vastus lateralis, young", age 18.2-27.9 y).
The 7 old men with metabolic syndrome ("old SX") are excluded.
GEO values are non-log (min ~20, max ~23,000), so log2(x + 1) is applied. Transcript clusters
whose gene_assignment names more than one distinct gene symbol are dropped.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from _ageing_common import (collapse, download, geo_series_base, hgnc_tables, out_dirs,
                            parse_series_matrix, read_annot_table, sha256, symbols_to_hgnc,
                            write_outputs)

ID = "GSE136344"
GPL = "GPL5175"


def gene_assignment_symbol(cell) -> str | None:
    """Return the gene symbol from an Affymetrix 'gene_assignment' cell if it names exactly one distinct symbol, else None.

    Entries are separated by '///' and fields by '//'; the symbol is taken as the second field.
    """
    if not isinstance(cell, str) or cell.strip() in ("", "---"):
        return None
    syms = set()
    for entry in cell.split("///"):
        parts = [p.strip() for p in entry.split("//")]
        if len(parts) >= 2 and parts[1] and parts[1] != "---":
            syms.add(parts[1])
    return next(iter(syms)) if len(syms) == 1 else None


def main() -> None:
    """Build the healthy old (case) vs healthy young (control) men dataset, unpaired, from exon-array data.

    The metabolic-syndrome ('old SX') samples are excluded.
    """
    out, raw = out_dirs(ID)
    urls = {
        "series_matrix": f"{geo_series_base(ID)}/matrix/{ID}_series_matrix.txt.gz",
        "annot": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={GPL}&targ=self&form=text&view=data",
    }
    files = {
        "series_matrix": download(urls["series_matrix"], raw / f"{ID}_series_matrix.txt.gz"),
        "annot": download(urls["annot"], raw / f"{GPL}_platform_table.txt"),
    }

    sm, series, expr = parse_series_matrix(files["series_matrix"], read_table=True)
    assert sm["ch_tissue"].str.lower().str.contains("vastus lateralis").all()
    src = sm["source_name_ch1"].str.lower()
    healthy = sm["ch_disease state"].str.lower() == "healthy"
    sel = sm[healthy & src.isin(["vastus lateralis, young", "vastus lateralis, old"])].copy()
    sel["label"] = sel["source_name_ch1"].str.lower().map(
        {"vastus lateralis, old": "case", "vastus lateralis, young": "control"})
    assert (sm.loc[~sm.index.isin(sel.index), "source_name_ch1"].str.lower() == "vastus lateralis, old sx").all()

    vmax = float(np.nanmax(expr.values))
    assert vmax > 100
    expr = np.log2(expr.clip(lower=0) + 1)

    annot = read_annot_table(files["annot"])
    _, _, approved, synonym = hgnc_tables()
    raw_sym = annot["gene_assignment"].map(gene_assignment_symbol).dropna()
    sym = symbols_to_hgnc(raw_sym, approved, synonym)
    expr = collapse(expr[list(sel["gsm"])], sym, "mean")

    samples = pd.DataFrame({
        "sample_id": sel["gsm"], "label": sel["label"],
        "sex": sel["ch_gender"].str.lower(), "age": pd.to_numeric(sel["ch_age (y)"]),
        "pair_id": "", "original_group": sel["source_name_ch1"] + "; " + sel["ch_disease state"],
    })
    meta = {
        "dataset_id": ID, "accession": ID, "title": series["title"][0],
        "contrast": "healthy old men vs healthy young men (metabolic-syndrome group excluded)",
        "endpoint_category": "ageing",
        "case_definition": "source 'vastus lateralis, old' and disease state 'healthy'",
        "control_definition": "source 'vastus lateralis, young' and disease state 'healthy'",
        "muscle": "vastus lateralis",
        "muscle_evidence": {"quote": "tissue: vastus lateralis muscle",
                            "source": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136344 (sample characteristics, all samples)"},
        "assay": "microarray_log2", "platform": "GPL5175 Affymetrix Human Exon 1.0 ST (transcript cluster)",
        "value_scale": f"log2(x+1) applied by this script (GEO RMA values exported on linear scale, max {vmax:.0f})",
        "paired": False, "pmid": "33921590",
        "source_urls": list(urls.values()),
        "sha256": {p.name: sha256(p) for p in files.values()},
        "notes": ("All men. 7 'old SX' (metabolic syndrome) samples excluded. Transcript clusters mapped via "
                  "gene_assignment (kept only if exactly one distinct symbol), then to HGNC approved symbols; "
                  "per-gene mean."),
    }
    write_outputs(ID, expr, samples, meta, integer=False)


if __name__ == "__main__":
    main()
