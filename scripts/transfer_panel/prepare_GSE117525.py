"""Prepare GSE117525 for the transfer panel (endpoint category: frailty).

Source: GEO GSE117525 "Expression of protocadherin gamma in skeletal muscle tissue is associated
with age and muscle weakness" (PMID 27239416)
  - series matrix: <GEO>/GSE117nnn/GSE117525/matrix/GSE117525_series_matrix.txt.gz
  - platform:      GPL20880 (HuGene 1.1 ST, Brainarray HuGene11st_Hs_ENTREZG_18.0.0 custom CDF);
                   probe set -> Entrez ID from the GPL table column SPOT_ID (ENTREZ_GENE_ID),
                   Entrez -> HGNC approved symbol via data/raw/hgnc_complete_set.txt.

Inclusion checks:
  - Homo sapiens, bulk muscle biopsy microarray, RMA log2 values in the series matrix.
  - Muscle: GEO characteristic "tissue: vastus lateralis".
Contrast (fixed from metadata only): characteristic "group" == "Frail (baseline)" = case vs
"Healthy older (baseline)" = control. Post-training samples and young adults dropped.
Both sexes kept. Unpaired.
"""
from __future__ import annotations

import pandas as pd

from _sarcfrail_common import (collapse, download, geo_series_base, hgnc_maps, out_dirs,
                               parse_series_matrix, sha256, write_outputs)

ID = "GSE117525"
GPL = "GPL20880"


def main() -> None:
    """Build the baseline frail (case) vs healthy older (control) dataset, unpaired, from a microarray.

    Probe sets are mapped probe -> Entrez (platform SPOT_ID) -> HGNC symbol; post-training samples are excluded.
    """
    out, raw = out_dirs(ID)
    base = geo_series_base(ID)
    urls = {
        "GSE117525_series_matrix.txt.gz": f"{base}/matrix/GSE117525_series_matrix.txt.gz",
        f"{GPL}_table.txt": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={GPL}"
                            "&targ=self&form=text&view=data",
    }
    files = {k: download(u, raw / k) for k, u in urls.items()}

    smp, series, expr = parse_series_matrix(files["GSE117525_series_matrix.txt.gz"], read_table=True)
    assert (smp["ch_tissue"] == "vastus lateralis").all()
    assert (smp["platform_id"] == GPL).all()
    lab = {"Frail (baseline)": "case", "Healthy older (baseline)": "control"}
    smp = smp[smp["ch_group"].isin(lab)].copy()
    assert smp["source_name_ch1"].str.contains("before or without").all()
    assert smp["ch_subjectid"].is_unique, "duplicate subjects among baseline samples"

    # GPL table (SOFT text): rows between !platform_table_begin / !platform_table_end
    lines = open(files[f"{GPL}_table.txt"], encoding="utf-8", errors="replace").read().splitlines()
    i0 = lines.index("!platform_table_begin") + 1
    i1 = lines.index("!platform_table_end")
    from io import StringIO
    gpl = pd.read_csv(StringIO("\n".join(lines[i0:i1])), sep="\t", dtype=str)
    gpl = gpl.dropna(subset=["SPOT_ID"])
    gpl = gpl[~gpl["SPOT_ID"].str.contains("///")]
    probe_entrez = dict(zip(gpl["ID"], gpl["SPOT_ID"].str.strip()))

    _, ent_map, _ = hgnc_maps()
    expr = expr[list(smp["gsm"])].apply(pd.to_numeric, errors="coerce")
    sym = pd.Series(expr.index, index=expr.index).map(probe_entrez).map(ent_map)
    vmax = float(expr.max().max())
    log_note = "values already log2 (RMA)"
    if vmax > 100:
        import numpy as np
        expr = np.log2(expr + 1)
        log_note = "values looked non-log (max > 100); applied log2(x+1)"
    expr = collapse(expr, sym, "mean")

    samples = pd.DataFrame({
        "sample_id": smp["gsm"].values,
        "label": smp["ch_group"].map(lab).values,
        "sex": smp["ch_sex"].map({"M": "male", "F": "female"}).values,
        "age": pd.to_numeric(smp["ch_age (yrs)"], errors="coerce").values,
        "pair_id": "",
        "original_group": smp["ch_group"].values,
    })
    meta = {
        "dataset_id": ID,
        "accession": ID,
        "title": series["title"][0],
        "contrast": "(pre-)frail older adults vs healthy older adults, baseline (pre-training) biopsies",
        "endpoint_category": "frailty",
        "case_definition": "GEO characteristic group = 'Frail (baseline)' ((pre-)frail older adults)",
        "control_definition": "GEO characteristic group = 'Healthy older (baseline)'",
        "muscle": "vastus lateralis",
        "muscle_evidence": "GEO sample characteristic 'tissue: vastus lateralis'; source name "
                           "'Muscle biopsy from vastus lateralis, ... before or without resistance-type "
                           "exercise training' - https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525",
        "assay": "microarray_log2",
        "platform": "GPL20880 (Affymetrix HuGene 1.1 ST, Brainarray ENTREZG v18 custom CDF)",
        "value_scale": f"RMA log2 from series matrix; {log_note}; probe sets -> Entrez -> HGNC symbol, "
                       "duplicates averaged",
        "paired": False,
        "pmid": ";".join(series.get("pubmed_id", [])),
        "source_urls": list(urls.values()),
        "sha256": {k: sha256(p) for k, p in files.items()},
        "notes": "Dropped young adults and all post-training samples (group '... (after training)'). "
                 "Characteristic rows are misaligned in GEO, so they were parsed per cell as key:value.",
    }
    write_outputs(ID, expr, samples, meta, integer=False)


if __name__ == "__main__":
    main()
