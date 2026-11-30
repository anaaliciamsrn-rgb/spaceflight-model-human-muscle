"""Prepare GSE9103 (Lanza et al. 2008, trained or sedentary young and old subjects) for the transfer panel.

Source: GEO GSE9103 (PMID 18716044, PMC2570389), Affymetrix HG-U133 Plus 2.0 (GPL570);
series matrix (dChip quantile-normalised PM-only MBEI values, linear scale) and the GEO
platform annotation GPL570.annot.gz.

Inclusion checks:
  - Homo sapiens, bulk muscle biopsy, expression microarray with per-sample normalised values.
  - Muscle: GEO source names "Vastus Lateralis muscle,<group> subject"; overall design
    "Skeletal muscle transcript profiling was done using Vastus Lateralis muscle biopsy samples".
  - Healthy: publication abstract "42 healthy sedentary and endurance-trained young (18-30 years
    old) and older (59-76 years old) subjects".

Contrast (ageing): SEDENTARY subjects only, to avoid the training confound.
case = "Old sedentary subject" (OS), control = "Young sedentary subject" (YS).
Excluded: trained groups (OT, YT) and GSM230407 (YS1), which the GEO overall design states
"didn't pass the Quality Control Step of dChip".

Value scale: GEO values are non-log (max ~19,700) with dChip outlier calls left blank; this
script applies log2(x + 1), averages probes per HGNC gene ignoring blanks, and drops genes
that are still missing in any selected sample. Probes annotated to more than one gene are
dropped.
Sex: per-sample sex is not in GEO (design: "men and women"); chromosomal sex is inferred from
XIST vs chrY probes (label-agnostic; _ageing_common.infer_sex), left empty if not clear-cut.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from _ageing_common import (collapse, download, geo_platform_annot_url, geo_series_base,
                            hgnc_tables, infer_sex, out_dirs, parse_series_matrix, read_annot_table,
                            sha256, single_symbol, symbols_to_hgnc, write_outputs)

ID = "GSE9103"
GPL = "GPL570"
QC_FAILED = {"GSM230407"}  # YS1, failed dChip QC per GEO overall design


def main() -> None:
    """Build the old (case) vs young (control) sedentary adult dataset, unpaired, excluding QC-failed arrays.

    GEO has no per-sample sex, so sex is inferred from XIST vs chrY expression (infer_sex) and the table is
    saved to raw/sex_inference.csv.
    """
    out, raw = out_dirs(ID)
    urls = {
        "series_matrix": f"{geo_series_base(ID)}/matrix/{ID}_series_matrix.txt.gz",
        "annot": geo_platform_annot_url(GPL),
    }
    files = {k: download(u, raw / u.rsplit("/", 1)[1]) for k, u in urls.items()}

    sm, series, expr = parse_series_matrix(files["series_matrix"], read_table=True)
    assert sm["source_name_ch1"].str.lower().str.startswith("vastus lateralis").all()
    design = " ".join(series.get("overall_design", []))
    assert "YS1" in design and "Quality Control" in design
    src = sm["source_name_ch1"].str.lower()
    grp = np.where(src.str.endswith("old sedentary subject"), "OS",
                   np.where(src.str.endswith("young sedentary subject"), "YS", ""))
    sm["grp"] = grp
    sel = sm[(sm["grp"] != "") & ~sm["gsm"].isin(QC_FAILED)].copy()
    sel["label"] = sel["grp"].map({"OS": "case", "YS": "control"})
    assert sel["title"].str.contains(r"\((?:OS|YS)\d+\)").all()

    vmax = float(np.nanmax(expr.values))
    assert vmax > 100
    e = np.log2(expr[list(sel["gsm"])].clip(lower=0) + 1)

    annot = read_annot_table(files["annot"])
    _, _, approved, synonym = hgnc_tables()
    raw_sym = annot["Gene symbol"].map(single_symbol).dropna()
    sym = symbols_to_hgnc(raw_sym, approved, synonym)
    e = collapse(e, sym, "mean")
    n_before = e.shape[0]
    e = e.dropna(axis=0, how="any")

    sex, sex_tbl = infer_sex(e)
    sex_tbl.to_csv(raw / "sex_inference.csv")

    samples = pd.DataFrame({
        "sample_id": sel["gsm"].values, "label": sel["label"].values, "sex": sex[sel["gsm"]].values,
        "age": "", "pair_id": "", "original_group": sel["source_name_ch1"].values,
    })
    meta = {
        "dataset_id": ID, "accession": ID, "title": series["title"][0],
        "contrast": "older (59-76 y) vs young (18-30 y) healthy sedentary adults",
        "endpoint_category": "ageing",
        "case_definition": "GEO source 'Vastus Lateralis muscle,old sedentary subject'",
        "control_definition": "GEO source 'Vastus Lateralis muscle,young sedentary subject' (YS1 excluded, failed QC)",
        "muscle": "vastus lateralis",
        "muscle_evidence": {"quote": "Skeletal muscle transcript profiling was done using  Vastus Lateralis muscle biopsy samples",
                            "source": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE9103 (series overall design; sample source names)"},
        "assay": "microarray_log2", "platform": "GPL570 Affymetrix Human Genome U133 Plus 2.0",
        "value_scale": (f"log2(x+1) applied by this script (GEO dChip MBEI values non-log, max {vmax:.0f}); "
                        f"genes still missing in any selected sample dropped ({n_before - e.shape[0]} genes)"),
        "paired": False, "pmid": "18716044",
        "source_urls": list(urls.values()),
        "sha256": {p.name: sha256(p) for p in files.values()},
        "sex_source": ("inferred from expression (XIST vs chrY genes "
                       f"{sex_tbl.attrs.get('y_genes')}; clear gap: {sex_tbl.attrs.get('clear_gap')}); "
                       "GEO has no per-sample sex"),
        "notes": ("Sedentary groups only; endurance-trained groups excluded to avoid the training confound. "
                  "The publication reports the older range as 59-76 y; the GEO group label (not a 60-y cutoff) defines case. Per-sample age not deposited."),
    }
    write_outputs(ID, e, samples, meta, integer=False)


if __name__ == "__main__":
    main()
