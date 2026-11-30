"""Shared helpers for the ageing (older vs young) transfer-panel preparation scripts.

Used by prepare_GSE164471.py, prepare_GSE1428.py, prepare_GSE136344.py,
prepare_GSE8479.py, prepare_GSE97084.py, prepare_GSE175495.py,
prepare_GSE249921.py and prepare_GSE9103.py.

Only data handling lives here: downloading, hashing, GEO series-matrix parsing,
GPL annotation parsing, HGNC identifier mapping, label-agnostic normalisation,
chromosomal-sex inference for cohorts whose GEO record has no sex field, and
writing the standard output files. No group statistics are computed.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import re
import urllib.request
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
PANEL_DIR = REPO / "data" / "raw" / "transfer_panel"
HGNC_PATH = REPO / "data" / "raw" / "hgnc_complete_set.txt"

# chrY genes and XIST used only for chromosomal-sex inference (never for grouping).
Y_GENES = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY", "NLGN4Y"]


def geo_series_base(gse: str) -> str:
    """Return the GEO FTP directory URL of a series (e.g. GSE164471 -> .../series/GSE164nnn/GSE164471)."""
    stub = gse[:-3] + "nnn" if len(gse) > 6 else "GSE" + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}"


def geo_platform_annot_url(gpl: str) -> str:
    """Return the GEO FTP URL of a platform's <GPL>.annot.gz annotation file."""
    stub = gpl[:-3] + "nnn" if len(gpl) > 6 else "GPLnnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{stub}/{gpl}/annot/{gpl}.annot.gz"


def out_dirs(dataset_id: str) -> tuple[Path, Path]:
    """Return (output dir, raw-download dir) for a dataset under the panel directory, creating the raw dir."""
    out = PANEL_DIR / dataset_id
    raw = out / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    return out, raw


def download(url: str, dest: Path) -> Path:
    """Download url to dest unless a non-empty file already exists; streams to a .part file, then renames."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "transfer-panel-prep/1.0"})
    with urllib.request.urlopen(req, timeout=900) as r, open(tmp, "wb") as fh:
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            fh.write(chunk)
    tmp.replace(dest)
    return dest


def sha256(path: Path) -> str:
    """Return the hex SHA-256 digest of a file (read in 1 MiB chunks); recorded in meta.json."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def open_text(path: Path):
    """Open a plain or .gz file as UTF-8 text (undecodable bytes replaced, newlines left untranslated)."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="")
    return open(path, "rt", encoding="utf-8", errors="replace", newline="")


def _split(line: str) -> list[str]:
    """Split a tab-separated series-matrix line into cells, stripping whitespace and surrounding quotes."""
    return [c.strip().strip('"') for c in line.rstrip("\r\n").split("\t")]


def parse_series_matrix(path: Path, read_table: bool = False):
    """Return (samples DataFrame, series dict, expression DataFrame or None).

    Characteristics are parsed per cell as 'key: value' (keys lower-cased).
    """
    series: dict[str, list[str]] = {}
    sample_rows: dict[str, list[list[str]]] = {}
    table_lines: list[str] = []
    in_table = False
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                if not read_table:
                    break
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                table_lines.append(line)
                continue
            if line.startswith("!Series_"):
                parts = _split(line)
                series.setdefault(parts[0][len("!Series_"):], []).extend(parts[1:])
            elif line.startswith("!Sample_"):
                parts = _split(line)
                sample_rows.setdefault(parts[0][len("!Sample_"):], []).append(parts[1:])
    gsm = sample_rows["geo_accession"][0]
    df = pd.DataFrame({"gsm": gsm})
    for key in ("title", "source_name_ch1", "platform_id"):
        if key in sample_rows:
            df[key] = sample_rows[key][0]
    if "description" in sample_rows:
        df["description"] = [" | ".join(v) for v in zip(*sample_rows["description"])]
    chars: list[dict[str, str]] = [dict() for _ in gsm]
    for row in sample_rows.get("characteristics_ch1", []):
        for i, cell in enumerate(row):
            if ":" in cell:
                k, v = cell.split(":", 1)
                chars[i].setdefault(k.strip().lower(), v.strip())
    df = pd.concat([df, pd.DataFrame(chars).add_prefix("ch_")], axis=1)
    expr = None
    if read_table and table_lines:
        expr = pd.read_csv(StringIO("".join(table_lines)), sep="\t", index_col=0)
        expr.index = expr.index.astype(str)
    return df, series, expr


def read_annot_table(path: Path) -> pd.DataFrame:
    """Read the data table of a GEO GPL .annot.gz or platform text file."""
    lines: list[str] = []
    started = False
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                started = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if started:
                lines.append(line)
    if not lines:  # files without begin/end markers: header starts with 'ID\t'
        with open_text(path) as fh:
            all_lines = fh.readlines()
        start = next(i for i, l in enumerate(all_lines) if l.startswith("ID\t"))
        lines = [l for l in all_lines[start:] if not l.startswith("!")]
    t = pd.read_csv(StringIO("".join(lines)), sep="\t", dtype=str, low_memory=False)
    t["ID"] = t["ID"].astype(str)
    return t.set_index("ID")


def hgnc_tables():
    """Return (ensembl->symbol, entrez->symbol, approved symbol set, alias/prev->symbol)."""
    h = pd.read_csv(HGNC_PATH, sep="\t", dtype=str, low_memory=False)
    h = h[h["status"] == "Approved"]
    ens = h.dropna(subset=["ensembl_gene_id"])
    ens_map = dict(zip(ens["ensembl_gene_id"].str.strip(), ens["symbol"].str.upper()))
    ent = h.dropna(subset=["entrez_id"])
    ent_map = dict(zip(ent["entrez_id"].str.strip().str.replace(r"\.0$", "", regex=True),
                       ent["symbol"].str.upper()))
    approved = set(h["symbol"].str.upper())
    # previous symbols first, then aliases; keep only unambiguous ones
    cand: dict[str, set[str]] = {}
    for col in ("prev_symbol", "alias_symbol"):
        for sym, other in zip(h["symbol"].str.upper(), h[col]):
            if isinstance(other, str):
                for o in other.split("|"):
                    o = o.strip().upper()
                    if o and o not in approved:
                        cand.setdefault(o, set()).add(sym)
    synonym = {k: next(iter(v)) for k, v in cand.items() if len(v) == 1}
    return ens_map, ent_map, approved, synonym


def strip_version(x: str) -> str:
    """Drop a trailing '.<digits>' version suffix from an ID (ENSG00000000003.14 -> ENSG00000000003)."""
    return re.sub(r"\.\d+$", "", str(x))


def symbols_to_hgnc(raw_symbols: pd.Series, approved: set[str], synonym: dict[str, str]) -> pd.Series:
    """Map raw gene symbols to HGNC approved symbols (approved as-is, else unique prev/alias)."""
    s = raw_symbols.astype(str).str.strip().str.upper()
    out = s.where(s.isin(approved))
    miss = out.isna() & s.notna()
    out[miss] = s[miss].map(synonym)
    return out


def single_symbol(cell) -> str | None:
    """Return the symbol if the annotation names exactly one gene, else None."""
    if not isinstance(cell, str) or not cell.strip() or cell.strip() == "---":
        return None
    if "///" in cell:
        return None
    return cell.strip()


def collapse(expr: pd.DataFrame, symbols: pd.Series, how: str) -> pd.DataFrame:
    """Map rows to symbols, drop unmapped, collapse duplicates (sum or mean)."""
    s = symbols.reindex(expr.index)
    keep = s.notna()
    e = expr.loc[keep].copy()
    e.index = s[keep].str.upper().values
    e.index.name = "gene"
    e = e.groupby(level=0).sum() if how == "sum" else e.groupby(level=0).mean()
    return e.sort_index()


def quantile_normalize(df: pd.DataFrame) -> pd.DataFrame:
    """Label-agnostic quantile normalisation across columns (ties get the mean rank value)."""
    ranked_mean = np.sort(df.values, axis=0).mean(axis=1)
    ranks = df.rank(axis=0, method="average").values - 1.0
    lo = np.floor(ranks).astype(int)
    hi = np.ceil(ranks).astype(int)
    frac = ranks - lo
    vals = ranked_mean[lo] * (1 - frac) + ranked_mean[hi] * frac
    return pd.DataFrame(vals, index=df.index, columns=df.columns)


def infer_sex(expr_log: pd.DataFrame) -> tuple[pd.Series, pd.DataFrame]:
    """Infer chromosomal sex from XIST vs chrY genes on a log2 gene x sample matrix.

    score = mean(available chrY genes) - XIST (log2 scale). Samples are split at the
    largest gap of the sorted scores; the high-score cluster is called male. Calls are
    kept only when the split is clear-cut: the gap exceeds 3x the larger within-cluster
    SD, and the male cluster has >= 1 log2 unit higher mean chrY and >= 1 unit lower
    mean XIST than the female cluster. Otherwise every call is left empty.
    This never uses the case/control labels.
    """
    y = [g for g in Y_GENES if g in expr_log.index]
    if "XIST" not in expr_log.index or not y:
        return pd.Series("", index=expr_log.columns), pd.DataFrame()
    yv = expr_log.loc[y].mean(axis=0)
    xv = expr_log.loc["XIST"]
    score = yv - xv
    srt = np.sort(score.values)
    gaps = np.diff(srt)
    k = int(np.argmax(gaps))
    thr = (srt[k] + srt[k + 1]) / 2
    male = score > thr
    calls = pd.Series(np.where(male, "male", "female"), index=expr_log.columns)
    ok = (gaps[k] > 3 * max(np.std(srt[: k + 1]), np.std(srt[k + 1:]), 1e-9)
          and yv[male].mean() - yv[~male].mean() >= 1
          and xv[~male].mean() - xv[male].mean() >= 1)
    tbl = pd.DataFrame({"chrY_mean_log2": yv, "XIST_log2": xv, "score": score, "call": calls})
    if not ok:
        calls[:] = ""
        tbl["call"] = ""
    tbl.attrs["clear_gap"] = bool(ok)
    tbl.attrs["y_genes"] = y
    return calls, tbl


def write_outputs(dataset_id: str, expr: pd.DataFrame, samples: pd.DataFrame, meta: dict,
                  integer: bool) -> None:
    """Validate and write expression.csv.gz, samples.csv and meta.json for one dataset.

    samples needs sample_id and label ('case'/'control'); sex must be male/female/empty. Missing standard
    columns are filled with ''. Expression columns are reordered to match samples and must have no NaN;
    with integer=True values must already be whole counts and are cast to int64. Sample counts and the gene
    count are added to meta.
    """
    out, _ = out_dirs(dataset_id)
    samples = samples.copy()
    cols = ["sample_id", "label", "sex", "age", "pair_id", "original_group"]
    for c in cols:
        if c not in samples:
            samples[c] = ""
    samples = samples[cols]
    assert samples["sample_id"].is_unique
    assert set(samples["label"]) <= {"case", "control"}
    assert set(samples["sex"].fillna("")) <= {"male", "female", ""}
    expr = expr[list(samples["sample_id"])]
    assert expr.index.is_unique
    assert not expr.isna().any().any(), "missing values in expression"
    if integer:
        assert np.allclose(expr.values, np.round(expr.values)), "counts are not integers"
        expr = expr.round().astype(np.int64)
    expr.to_csv(out / "expression.csv.gz", compression="gzip")
    samples.to_csv(out / "samples.csv", index=False)
    meta = dict(meta)
    meta["n_case"] = int((samples["label"] == "case").sum())
    meta["n_control"] = int((samples["label"] == "control").sum())
    meta["n_male"] = int((samples["sex"] == "male").sum())
    meta["n_female"] = int((samples["sex"] == "female").sum())
    meta["n_genes"] = int(expr.shape[0])
    with open(out / "meta.json", "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=2, ensure_ascii=False)
    print(f"{dataset_id}: genes={expr.shape[0]} case={meta['n_case']} control={meta['n_control']} "
          f"male={meta['n_male']} female={meta['n_female']}")
