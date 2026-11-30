"""Shared helpers for the sarcopenia / frailty transfer-panel preparation scripts.

Used by prepare_GSE174106.py, prepare_GSE144304.py, prepare_GSE117525.py and the
other prepare_<ID>.py scripts written for the sarcopenia/frailty categories.
Only data handling lives here: downloading, hashing, GEO series-matrix parsing,
HGNC identifier mapping and writing the standard output files. No statistics.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import re
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
PANEL_DIR = REPO / "data" / "raw" / "transfer_panel"
HGNC_PATH = REPO / "data" / "raw" / "hgnc_complete_set.txt"


def geo_series_base(gse: str) -> str:
    """Return the GEO FTP directory URL of a series (e.g. GSE174106 -> .../series/GSE174nnn/GSE174106)."""
    stub = gse[:-3] + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}"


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
    with urllib.request.urlopen(req, timeout=600) as r, open(tmp, "wb") as fh:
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


def _open_text(path: Path):
    """Open a plain or .gz file as UTF-8 text (undecodable bytes replaced)."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def _split(line: str) -> list[str]:
    """Split a tab-separated series-matrix line into cells, stripping whitespace and surrounding quotes."""
    return [c.strip().strip('"') for c in line.rstrip("\n").split("\t")]


def parse_series_matrix(path: Path, read_table: bool = False):
    """Return (samples DataFrame, series dict, expression DataFrame or None).

    Characteristics are parsed per cell as 'key: value' so that misaligned
    characteristic rows (common in GEO) are handled correctly.
    """
    series: dict[str, list[str]] = {}
    sample_rows: dict[str, list[list[str]]] = {}
    table_lines: list[str] = []
    in_table = False
    with _open_text(path) as fh:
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
    for key in ("title", "source_name_ch1", "platform_id", "description"):
        if key in sample_rows:
            df[key] = sample_rows[key][0]
    chars: list[dict[str, str]] = [dict() for _ in gsm]
    for row in sample_rows.get("characteristics_ch1", []):
        for i, cell in enumerate(row):
            if ":" in cell:
                k, v = cell.split(":", 1)
                chars[i][k.strip().lower()] = v.strip()
    ch = pd.DataFrame(chars)
    df = pd.concat([df, ch.add_prefix("ch_")], axis=1)
    expr = None
    if read_table and table_lines:
        from io import StringIO

        expr = pd.read_csv(StringIO("".join(table_lines)), sep="\t", index_col=0)
        expr.index = expr.index.astype(str)
    return df, series, expr


def hgnc_maps() -> tuple[dict[str, str], dict[str, str], set[str]]:
    """Return (Ensembl ID -> symbol, Entrez ID -> symbol, set of symbols) from HGNC Approved genes, symbols upper-cased."""
    h = pd.read_csv(HGNC_PATH, sep="\t", dtype=str, low_memory=False)
    h = h[h["status"] == "Approved"]
    ens = h.dropna(subset=["ensembl_gene_id"])
    ens_map = dict(zip(ens["ensembl_gene_id"].str.strip(), ens["symbol"].str.upper()))
    ent = h.dropna(subset=["entrez_id"])
    ent_map = dict(zip(ent["entrez_id"].str.strip().str.replace(r"\.0$", "", regex=True),
                       ent["symbol"].str.upper()))
    symbols = set(h["symbol"].str.upper())
    return ens_map, ent_map, symbols


def strip_version(x: str) -> str:
    """Drop a trailing '.<digits>' version suffix from an ID (ENSG00000000003.14 -> ENSG00000000003)."""
    return re.sub(r"\.\d+$", "", str(x))


def collapse(expr: pd.DataFrame, symbols: pd.Series, how: str) -> pd.DataFrame:
    """Map rows to symbols, drop unmapped, collapse duplicates (sum or mean)."""
    s = symbols.reindex(expr.index)
    keep = s.notna()
    e = expr.loc[keep].copy()
    e.index = s[keep].str.upper().values
    e.index.name = "gene"
    if how == "sum":
        e = e.groupby(level=0).sum()
    else:
        e = e.groupby(level=0).mean()
    return e.sort_index()


def write_outputs(dataset_id: str, expr: pd.DataFrame, samples: pd.DataFrame, meta: dict,
                  integer: bool) -> None:
    """Validate and write expression.csv.gz, samples.csv and meta.json for one dataset.

    Missing standard sample columns are filled with ''. label must be 'case'/'control'; expression columns
    are reordered to match samples. With integer=True values must already be whole counts and are cast to
    int64. Group sizes (sex counts need a 'sex' value of male/female) and gene count are added to meta.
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
    expr = expr[list(samples["sample_id"])]
    assert expr.index.is_unique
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
