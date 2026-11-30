"""Prepare GSE24215 for the transfer panel.

Source: GEO GSE24215 (Alibegovic et al. 2010, PMID 20739510), "Insulin resistance induced by physical
inactivity is associated with multiple transcriptional changes in skeletal muscle in young men"
(9-10 days of bed rest). Agilent Whole Human Genome 4x44K one-colour arrays (GPL6480).

Why raw files instead of the series matrix: the series-matrix values are GeneSpring values after
"baseline transformation to median of all samples", i.e. per-gene centred across samples, which
removes absolute per-sample expression. We therefore rebuild per-sample values from the deposited
Agilent Feature Extraction files (GSE24215_RAW.tar): gProcessedSignal of non-control features,
median over replicate features of the same probe, log2, then a per-sample shift to the 75th
percentile (the authors' per-chip normalisation), re-centred on the mean 75th percentile of the
selected arrays so values stay on a log2-intensity scale. Probe -> symbol from GPL6480 annot.gz.

Inclusion checks
- Human (healthy young men), bulk muscle biopsy tissue.
- Muscle: GEO source name "vastus lateralis muscle, pre inactivity, basal" / "..., post inactivity, basal".
- Assay: expression microarray, per-sample normalised log2 values + platform annotation.
- Contrast (fixed from metadata only): basal biopsy after bed rest (t10 basal, case) vs basal
  biopsy before bed rest (t0 basal, control). Insulin-stimulated, retraining (t40) and technical
  replicate ("_techrep") arrays are excluded.
- Pairing: titles Muscle_t<time>_<state>_rep<k>, k = 1..10 with one array per condition each,
  matching the "5 samples from 10 subjects" design; pair_id = k (inferred from the title).
"""
from __future__ import annotations

import gzip
import io
import tarfile

import numpy as np
import pandas as pd

import _disuse_common as C

GSE = "GSE24215"
GPL = "GPL6480"


def read_fe(fileobj) -> pd.Series:
    """Agilent Feature Extraction text -> gProcessedSignal per ProbeName (non-control, median of replicates)."""
    text = fileobj.read().decode("utf-8", errors="replace").splitlines()
    start = next(i for i, l in enumerate(text) if l.startswith("FEATURES"))
    df = pd.read_csv(io.StringIO("\n".join(text[start:])), sep="\t", low_memory=False)
    df = df[df["ControlType"] == 0]
    return df.groupby("ProbeName")["gProcessedSignal"].median()


def main() -> None:
    """Build the paired bed-rest dataset: basal biopsy after bed rest (T10, case) vs before (T0, control), men only.

    Expression is rebuilt from the raw Agilent files in the RAW tar rather than the series matrix.
    """
    out, raw = C.out_dirs(GSE)
    meta_df, meta_path, meta_url = C.fetch_gsm_meta(GSE, raw)
    tar_url = C.suppl_url(GSE, f"{GSE}_RAW.tar")
    tar = C.download(tar_url, raw / f"{GSE}_RAW.tar")
    an_url = C.gpl_annot_url(GPL)
    an = C.download(an_url, raw / f"{GPL}.annot.gz")

    m = meta_df.copy()
    assert m["source_name_ch1"].str.startswith("vastus lateralis muscle").all()
    tt = m["title"].str.extract(r"^Muscle_t(\d+)_(basal|insulin)[_-]rep(\d+)(_techrep)?$")
    assert tt[0].notna().all(), m.loc[tt[0].isna(), "title"]
    m["t"], m["state"], m["rep"], m["tech"] = tt[0], tt[1], tt[2], tt[3].notna()
    m = m[(~m["tech"]) & (m["state"] == "basal") & (m["t"].isin(["0", "10"]))].copy()
    m["label"] = m["t"].map({"10": "case", "0": "control"})
    m["sex"] = "male"
    m["age"] = ""
    m["pair_id"] = "S" + m["rep"].str.zfill(2)
    m["original_group"] = "source=" + m["source_name_ch1"] + "; title=" + m["title"]
    m["sample_id"] = m["gsm"]
    ok = m.groupby("pair_id")["label"].transform(lambda s: sorted(s) == ["case", "control"])
    m = m[ok]

    want = set(m["sample_id"])
    sig = {}
    with tarfile.open(tar) as tf:
        for mem in tf.getmembers():
            gsm = mem.name.split("_")[0].split(".")[0]
            if gsm not in want:
                continue
            f = tf.extractfile(mem)
            if mem.name.endswith(".gz"):
                f = gzip.GzipFile(fileobj=f)
            sig[gsm] = read_fe(f)
    assert set(sig) == want, want - set(sig)
    expr = pd.DataFrame(sig)[m["sample_id"]]
    expr = np.log2(expr.clip(lower=1.0))
    q75 = expr.quantile(0.75)
    expr = expr - q75 + q75.mean()
    genes, _ = C.microarray_to_genes(expr, C.read_gpl_annot(an))

    meta = {
        "title": "Insulin resistance induced by physical inactivity is associated with multiple transcriptional "
                 "changes in skeletal muscle in young men",
        "contrast": "basal vastus lateralis after bed rest (case) vs basal before bed rest (control), paired",
        "endpoint_category": "disuse_bed_rest",
        "case_definition": "basal (non-insulin-stimulated) vastus lateralis biopsy after bed rest (T10-B)",
        "control_definition": "basal vastus lateralis biopsy before bed rest (T0-B), same subject",
        "muscle": "vastus lateralis",
        "muscle_evidence": {"quote": "vastus lateralis muscle, post inactivity, basal",
                            "field": "GEO Sample source name (e.g. GSM595557); data processing: 'biopsies collected "
                                     "from the vastus lateralis muscle before bed rest in the basal (T0-B)'",
                            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE24215"},
        "assay": "microarray_log2",
        "platform": "GPL6480 Agilent-014850 Whole Human Genome Microarray 4x44K G4112F",
        "value_scale": "log2(gProcessedSignal) from the Agilent FE raw files, per-sample 75th-percentile shift "
                       "(re-centred on the mean 75th percentile); series-matrix values NOT used (per-gene baseline-"
                       "transformed by GeneSpring)",
        "paired": True,
        "pmid": "20739510",
        "source_urls": [meta_url, tar_url, an_url],
        "sha256": {p.name: C.sha256(p) for p in (meta_path, tar, an)},
        "notes": "Men only (series summary: '20 healthy, young men'; 10 had arrays). Insulin-clamp, retraining "
                 "(t40) and technical-replicate arrays excluded. pair_id inferred from the rep index in the "
                 "sample title. Bed rest length: nine days per GEO summary (title says t10).",
    }
    C.write_outputs(GSE, genes, m, meta)


if __name__ == "__main__":
    main()
