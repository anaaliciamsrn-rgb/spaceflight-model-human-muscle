"""Shared helpers for the disuse / bed-rest / immobilization transfer-panel preparation scripts.

Only data handling lives here (download, hashing, GEO parsing, gene-ID mapping, writing the
standard output files). No statistics are computed and no group comparison is made.
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import re
import shutil
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
RAW = REPO / "data" / "raw"
PANEL = RAW / "transfer_panel"
HGNC = RAW / "hgnc_complete_set.txt"

GEO_GSM_TEXT = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=gsm&form=text&view=brief"
NCBI_RAW_COUNTS = ("https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc={acc}"
                   "&format=file&file={acc}_raw_counts_GRCh38.p13_NCBI.tsv.gz")
GPL_ANNOT = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/{stub}nnn/{gpl}/annot/{gpl}.annot.gz"


def out_dirs(gse: str) -> tuple[Path, Path]:
    """Return (output dir, raw-download dir) for a series under the panel directory, creating the raw dir."""
    out = PANEL / gse
    raw = out / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    return out, raw


def download(url: str, dest: Path) -> Path:
    """Download url to dest unless it already exists (non-empty)."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    req = urllib.request.Request(url, headers={"User-Agent": "curl/8.4.0"})
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(req, timeout=600) as r, open(tmp, "wb") as f:
        shutil.copyfileobj(r, f)
    if dest.name.endswith(".gz"):
        with open(tmp, "rb") as f:
            if f.read(2) != b"\x1f\x8b":
                tmp.unlink()
                raise RuntimeError(f"{url} did not return a gzip file (bot check page?)")
    tmp.replace(dest)
    return dest


def sha256(path: Path) -> str:
    """Return the hex SHA-256 digest of a file (read in 1 MiB chunks); recorded in meta.json."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def gpl_annot_url(gpl: str) -> str:
    """Return the GEO FTP URL of a platform's <GPL>.annot.gz file (directory stub: number without last 3 digits + 'nnn')."""
    num = gpl[3:]
    stub = "GPL" + (num[:-3] if len(num) > 3 else "")
    return GPL_ANNOT.format(stub=stub, gpl=gpl)


def series_matrix_url(gse: str, filename: str | None = None) -> str:
    """Return the GEO FTP URL of a series matrix file (default <GSE>_series_matrix.txt.gz; filename overrides it)."""
    stub = gse[:-3] + "nnn"
    filename = filename or f"{gse}_series_matrix.txt.gz"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/matrix/{filename}"


def suppl_url(gse: str, filename: str) -> str:
    """Return the GEO FTP URL of a supplementary file of a series."""
    stub = gse[:-3] + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/suppl/{filename}"


# ----------------------------------------------------------------------------- GEO metadata
def parse_gsm_text(path: Path) -> pd.DataFrame:
    """Parse the GEO 'targ=gsm&form=text' dump into one row per GSM.

    characteristics 'key: value' pairs become columns prefixed with 'ch_'.
    """
    rows, cur = [], None
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("^SAMPLE"):
            cur = {"gsm": line.split("=", 1)[1].strip()}
            rows.append(cur)
            continue
        if cur is None or " = " not in line:
            continue
        k, v = line.split(" = ", 1)
        k = k.lstrip("!")
        if k == "Sample_characteristics_ch1":
            if ":" in v:
                ck, cv = v.split(":", 1)
                cur["ch_" + ck.strip().lower()] = cv.strip()
            else:
                cur.setdefault("ch_raw", v)
        elif k in ("Sample_title", "Sample_source_name_ch1", "Sample_platform_id"):
            cur[k.replace("Sample_", "")] = v
        elif k == "Sample_description":
            cur["description"] = (cur.get("description", "") + " | " + v).strip(" |")
    return pd.DataFrame(rows)


def fetch_gsm_meta(gse: str, raw: Path) -> tuple[pd.DataFrame, Path, str]:
    """Download the GEO per-sample text dump of a series into raw and parse it.

    Returns (sample metadata, local file path, source URL); the path and URL feed meta.json provenance.
    """
    url = GEO_GSM_TEXT.format(acc=gse)
    p = download(url, raw / f"{gse}_gsm_brief.txt")
    return parse_gsm_text(p), p, url


# ----------------------------------------------------------------------------- series matrix
def read_series_matrix(path: Path) -> pd.DataFrame:
    """Return the expression table (ID_REF index, GSM columns) of a GEO series matrix."""
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    s = lines.index("!series_matrix_table_begin") + 1
    e = lines.index("!series_matrix_table_end")
    df = pd.read_csv(io.StringIO("\n".join(lines[s:e])), sep="\t", index_col=0)
    df.index = df.index.astype(str)
    return df.apply(pd.to_numeric, errors="coerce")


def read_gpl_annot(path: Path) -> pd.Series:
    """Probe ID -> gene symbol from a GEO annot.gz (drops '///' multi-gene and empty)."""
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    start = next(i for i, l in enumerate(lines) if l.startswith("ID\t"))
    end = next((i for i, l in enumerate(lines) if l.startswith("!platform_table_end")), len(lines))
    df = pd.read_csv(io.StringIO("\n".join(lines[start:end])), sep="\t", dtype=str)
    sym = df.set_index("ID")["Gene symbol"].dropna()
    sym = sym[~sym.str.contains("///")]
    sym = sym.str.strip().str.upper()
    sym = sym[sym != ""]
    sym.index = sym.index.astype(str)
    return sym


def microarray_to_genes(expr: pd.DataFrame, probe2sym: pd.Series) -> tuple[pd.DataFrame, str]:
    """Map probes to symbols, log2 check, mean-collapse duplicate symbols."""
    mx = float(np.nanmax(expr.values))
    if mx > 100:
        expr = np.log2(expr.clip(lower=0) + 1)
        scale = f"series-matrix values were non-log (max {mx:.1f}); log2(x+1) applied"
    else:
        scale = f"log2 values as deposited in the series matrix (max {mx:.2f})"
    common = expr.index.intersection(probe2sym.index)
    e = expr.loc[common].copy()
    e.index = probe2sym.loc[common].values
    e = e.groupby(level=0).mean()
    e = e.dropna(how="all")
    e.index.name = "gene"
    return e, scale


# ----------------------------------------------------------------------------- HGNC mapping
def hgnc_maps() -> tuple[dict, dict, set]:
    """Return (Ensembl ID -> symbol, Entrez ID -> symbol, set of symbols) from HGNC Approved genes, symbols upper-cased."""
    h = pd.read_csv(HGNC, sep="\t", dtype=str, low_memory=False)
    h = h[h["status"] == "Approved"]
    ens = h.dropna(subset=["ensembl_gene_id"])
    ens_map = dict(zip(ens["ensembl_gene_id"].str.split(".").str[0], ens["symbol"].str.upper()))
    ent = h.dropna(subset=["entrez_id"])
    ent_map = dict(zip(ent["entrez_id"].str.replace(r"\.0$", "", regex=True), ent["symbol"].str.upper()))
    return ens_map, ent_map, set(h["symbol"].str.upper())


def counts_to_symbols(counts: pd.DataFrame, id_type: str) -> tuple[pd.DataFrame, dict]:
    """Map gene IDs (index) to HGNC approved symbols and SUM-collapse duplicates.

    id_type: 'ensembl' | 'entrez' | 'symbol'.
    """
    ens_map, ent_map, approved = hgnc_maps()
    idx = counts.index.astype(str)
    if id_type == "ensembl":
        sym = idx.str.split(".").str[0].map(ens_map)
    elif id_type == "entrez":
        sym = idx.str.replace(r"\.0$", "", regex=True).map(ent_map)
    elif id_type == "symbol":
        up = idx.str.upper()
        sym = pd.Index([s if s in approved else np.nan for s in up])
    else:
        raise ValueError(id_type)
    sym = pd.Series(sym, index=counts.index)
    keep = sym.notna()
    c = counts.loc[keep.values].copy()
    c.index = sym[keep].values
    c = c.groupby(level=0).sum()
    c = c.round().astype("int64")
    c.index.name = "gene"
    info = {"n_input_ids": int(len(counts)), "n_mapped_ids": int(keep.sum()), "n_genes_out": int(len(c))}
    return c, info


# ----------------------------------------------------------------------------- writing
def write_outputs(gse: str, expr: pd.DataFrame, samples: pd.DataFrame, meta: dict) -> None:
    """Validate and write expression.csv.gz, samples.csv and meta.json for one series.

    Missing standard sample columns are filled with ''. label must be 'case'/'control', sex male/female/empty,
    and gene symbols upper-case. Expression columns are reordered to match samples. meta gets dataset_id,
    accession and group/gene counts, and is written with its keys in a fixed order.
    """
    out, _ = out_dirs(gse)
    samples = samples.copy()
    cols = ["sample_id", "label", "sex", "age", "pair_id", "original_group"]
    for c in cols:
        if c not in samples:
            samples[c] = ""
    samples = samples[cols]
    assert samples["label"].isin(["case", "control"]).all()
    assert samples["sex"].isin(["male", "female", ""]).all()
    assert samples["sample_id"].is_unique
    expr = expr[samples["sample_id"].tolist()]
    assert expr.index.is_unique
    assert (expr.index == expr.index.str.upper()).all()
    expr.to_csv(out / "expression.csv.gz", compression="gzip")
    samples.to_csv(out / "samples.csv", index=False)
    meta = dict(meta)
    meta.update({
        "dataset_id": gse,
        "accession": gse,
        "n_case": int((samples["label"] == "case").sum()),
        "n_control": int((samples["label"] == "control").sum()),
        "n_male": int((samples["sex"] == "male").sum()),
        "n_female": int((samples["sex"] == "female").sum()),
        "n_genes": int(expr.shape[0]),
    })
    order = ["dataset_id", "accession", "title", "contrast", "endpoint_category", "case_definition",
             "control_definition", "muscle", "muscle_evidence", "assay", "platform", "value_scale",
             "paired", "n_case", "n_control", "n_male", "n_female", "n_genes", "pmid", "source_urls",
             "sha256", "notes"]
    meta = {k: meta.get(k) for k in order} | {k: v for k, v in meta.items() if k not in order}
    (out / "meta.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"{gse}: genes={expr.shape[0]} samples={expr.shape[1]} "
          f"case={meta['n_case']} control={meta['n_control']} male={meta['n_male']} female={meta['n_female']}")
