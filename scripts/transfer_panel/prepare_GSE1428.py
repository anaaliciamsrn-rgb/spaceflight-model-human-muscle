"""Prepare GSE1428 ("Skeletal muscle sarcopenia", young vs older men) for the transfer panel.

Source: GEO GSE1428 (Giresi et al. 2005, PMID 15687482), Affymetrix HG-U133A (GPL96);
series matrix (MAS5-type signal values) and the GEO platform annotation GPL96.annot.gz.

Inclusion checks:
  - Homo sapiens, bulk muscle biopsy, expression microarray with per-sample normalised values.
  - Muscle: GEO source name "vastus lateralis" for all 22 samples; sample description
    "Muscle biopsies were performed on the vastus lateralis."
  - Series summary: 10 young (19-25 y) and 12 older (70-80 y) male subjects.

Contrast (ageing): case = "Older (70-80 years old) male subject", control = "Young (18-25 years old)
male subject", taken from the GEO sample description. All subjects are men (series summary).
Values are not log-scaled in GEO (max ~18,000), so log2(x + 1) is applied. Probes annotated to
more than one gene ("///") are dropped; remaining probes are mapped to HGNC approved symbols and
averaged per gene.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from _ageing_common import (collapse, download, geo_platform_annot_url, geo_series_base,
                            hgnc_tables, out_dirs, parse_series_matrix, read_annot_table, sha256,
                            single_symbol, symbols_to_hgnc, write_outputs)

ID = "GSE1428"
GPL = "GPL96"


def main() -> None:
    """Build the older (case) vs young (control) healthy men dataset, unpaired, from a U133A microarray.

    Group comes from the GEO sample description; all subjects are male.
    """
    out, raw = out_dirs(ID)
    urls = {
        "series_matrix": f"{geo_series_base(ID)}/matrix/{ID}_series_matrix.txt.gz",
        "annot": geo_platform_annot_url(GPL),
    }
    files = {k: download(u, raw / u.rsplit("/", 1)[1]) for k, u in urls.items()}

    sm, series, expr = parse_series_matrix(files["series_matrix"], read_table=True)
    assert (sm["source_name_ch1"].str.lower() == "vastus lateralis").all()
    desc = sm["description"].str.split(".").str[0]
    sm["group"] = np.where(desc.str.startswith("Older"), "older",
                           np.where(desc.str.startswith("Young"), "young", ""))
    assert (sm["group"] != "").all()
    sm["label"] = sm["group"].map({"older": "case", "young": "control"})

    vmax = float(np.nanmax(expr.values))
    assert vmax > 100
    expr = np.log2(expr.clip(lower=0) + 1)

    annot = read_annot_table(files["annot"])
    _, _, approved, synonym = hgnc_tables()
    raw_sym = annot["Gene symbol"].map(single_symbol)
    sym = symbols_to_hgnc(raw_sym.dropna(), approved, synonym)
    expr = collapse(expr[list(sm["gsm"])], sym, "mean")

    samples = pd.DataFrame({
        "sample_id": sm["gsm"], "label": sm["label"], "sex": "male", "age": "",
        "pair_id": "", "original_group": desc,
    })
    meta = {
        "dataset_id": ID, "accession": ID, "title": series["title"][0],
        "contrast": "older (70-80 y) vs young (18-25 y) healthy men",
        "endpoint_category": "ageing",
        "case_definition": "GEO sample description 'Older (70-80 years old) male subject'",
        "control_definition": "GEO sample description 'Young (18-25 years old) male subject'",
        "muscle": "vastus lateralis",
        "muscle_evidence": {"quote": "Muscle biopsies were performed on the vastus lateralis.",
                            "source": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE1428 (sample description; source name 'vastus lateralis')"},
        "assay": "microarray_log2", "platform": "GPL96 Affymetrix Human Genome U133A",
        "value_scale": f"log2(x+1) applied by this script (GEO values non-log, max {vmax:.0f})",
        "paired": False, "pmid": "15687482",
        "source_urls": list(urls.values()),
        "sha256": {p.name: sha256(p) for p in files.values()},
        "notes": ("All subjects male (series summary: 10 young 19-25 y, 12 older 70-80 y). No per-sample age. "
                  "Probes with multiple genes dropped; symbols mapped to HGNC approved (unique prev/alias "
                  "symbols rescued); per-gene mean across probes."),
    }
    write_outputs(ID, expr, samples, meta, integer=False)


if __name__ == "__main__":
    main()
