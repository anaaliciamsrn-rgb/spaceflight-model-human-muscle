"""Prepare GSE8479 (Melov et al., "Resistance Exercise Reverses Aging in Human Skeletal Muscle").

Source: GEO GSE8479 (PMID 17520024), Illumina Sentrix Human-6 (GPL2700); series matrix and
GEO platform annotation GPL2700.annot.gz.

Inclusion checks:
  - Homo sapiens, bulk muscle biopsy, expression microarray.
  - Muscle: series overall design "A muscle biopsy was taken from the vastus lateralis muscle of
    the right or left leg (randomized) before exercise or immobilization (young people ...)
    and before ... and after ... the training period in older adults".
  - Healthy older (N = 25) and younger (N = 26) adults (series summary).

Contrast (ageing): baseline only. case = "Sample Group: O" (older, before training, 65-84 y),
control = "Sample Group: Y" (young, 18-28 y). The 14 post-training older samples ("OE") are
excluded.

Value scale: GEO states the deposited values are "Raw data (see related publication for
normalization procedure)", i.e. BeadStudio intensities without between-array normalisation.
This script therefore applies log2(x + 1) followed by label-agnostic quantile normalisation
across the 51 selected arrays. Probes annotated to more than one gene are dropped.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from _ageing_common import (collapse, download, geo_platform_annot_url, geo_series_base,
                            hgnc_tables, out_dirs, parse_series_matrix, quantile_normalize,
                            read_annot_table, sha256, single_symbol, symbols_to_hgnc,
                            write_outputs)

ID = "GSE8479"
GPL = "GPL2700"


def main() -> None:
    """Build the older (case) vs young (control) dataset, unpaired, from raw BeadStudio intensities.

    Values are log2(x+1) then quantile-normalised across the selected arrays (label-agnostic).
    """
    out, raw = out_dirs(ID)
    urls = {
        "series_matrix": f"{geo_series_base(ID)}/matrix/{ID}_series_matrix.txt.gz",
        "annot": geo_platform_annot_url(GPL),
    }
    files = {k: download(u, raw / u.rsplit("/", 1)[1]) for k, u in urls.items()}

    sm, series, expr = parse_series_matrix(files["series_matrix"], read_table=True)
    design = " ".join(series.get("overall_design", []))
    assert "vastus lateralis" in design
    grp = sm["ch_sample group"]
    sel = sm[grp.isin(["Y", "O"])].copy()
    sel["label"] = sel["ch_sample group"].map({"O": "case", "Y": "control"})

    vmax = float(np.nanmax(expr.values))
    e = np.log2(expr[list(sel["gsm"])].clip(lower=0) + 1)
    e = quantile_normalize(e)

    annot = read_annot_table(files["annot"])
    _, _, approved, synonym = hgnc_tables()
    raw_sym = annot["Gene symbol"].map(single_symbol).dropna()
    sym = symbols_to_hgnc(raw_sym, approved, synonym)
    e = collapse(e, sym, "mean")

    samples = pd.DataFrame({
        "sample_id": sel["gsm"], "label": sel["label"],
        "sex": sel["ch_gender"].map({"M": "male", "F": "female"}),
        "age": pd.to_numeric(sel["ch_age"]), "pair_id": "",
        "original_group": "Sample Group: " + sel["ch_sample group"],
    })
    meta = {
        "dataset_id": ID, "accession": ID, "title": series["title"][0],
        "contrast": "baseline healthy older adults vs young adults (post-training samples excluded)",
        "endpoint_category": "ageing",
        "case_definition": "GEO 'Sample Group: O' (older, before resistance training)",
        "control_definition": "GEO 'Sample Group: Y' (young)",
        "muscle": "vastus lateralis",
        "muscle_evidence": {"quote": "A muscle biopsy was taken from the vastus lateralis muscle of the right or left leg (randomized)",
                            "source": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE8479 (series overall design)"},
        "assay": "microarray_log2", "platform": "GPL2700 Sentrix HumanRef-8 / Human-6 Expression BeadChip (Illumina)",
        "value_scale": (f"GEO values are non-normalised BeadStudio intensities (max {vmax:.0f}); this script applies "
                        "log2(x+1) then quantile normalisation across the 51 selected arrays (label-agnostic)"),
        "paired": False, "pmid": "17520024",
        "source_urls": list(urls.values()),
        "sha256": {p.name: sha256(p) for p in files.values()},
        "notes": ("Deviation from the default microarray recipe: GEO deposits raw (un-normalised) intensities, so "
                  "quantile normalisation was added; flag if the central pipeline prefers to exclude raw-deposit "
                  "arrays. Older adults sampled before 6-month resistance training. Chip ID is recorded in GEO "
                  "(possible batch); young and old were distributed across the same chips."),
    }
    write_outputs(ID, e, samples, meta, integer=False)


if __name__ == "__main__":
    main()
