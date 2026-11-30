"""Shared helpers for the disease-related weakness / cachexia / exercise-training transfer-panel
preparation scripts (prepare_GSE262824.py, prepare_GSE78929.py, prepare_GSE157585.py,
prepare_GSE100281.py, prepare_GSE157712.py, prepare_GSE27536.py, prepare_GSE13205.py).

Only data handling lives here: download, hashing, GEO series-matrix parsing, gene-ID mapping to
HGNC approved symbols and writing the standard output files. No statistics are computed and no
group comparison is made.
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import shutil
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
RAW_ROOT = REPO / "data" / "raw"
PANEL = RAW_ROOT / "transfer_panel"
HGNC = RAW_ROOT / "hgnc_complete_set.txt"


# ----------------------------------------------------------------------------- paths / download
def out_dirs(dataset_id: str) -> tuple[Path, Path]:
    """Return (output dir, raw-download dir) for a dataset under the panel directory, creating the raw dir."""
    out = PANEL / dataset_id
    raw = out / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    return out, raw


def download(url: str, dest: Path) -> Path:
    """Download url to dest unless it already exists and is non-empty."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    req = urllib.request.Request(url, headers={"User-Agent": "curl/8.4.0"})
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(req, timeout=900) as r, open(tmp, "wb") as f:
        shutil.copyfileobj(r, f)
    if dest.name.endswith(".gz"):
        with open(tmp, "rb") as f:
            if f.read(2) != b"\x1f\x8b":
                tmp.unlink()
                raise RuntimeError(f"{url} did not return a gzip file")
    tmp.replace(dest)
    return dest


def sha256(path: Path) -> str:
    """Return the hex SHA-256 digest of a file (read in 1 MiB chunks); recorded in meta.json."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def series_matrix_url(gse: str) -> str:
    """Return the GEO FTP URL of a series' <GSE>_series_matrix.txt.gz file."""
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/matrix/{gse}_series_matrix.txt.gz"


def suppl_url(gse: str, filename: str) -> str:
    """Return the GEO FTP URL of a supplementary file of a series."""
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/suppl/{filename}"


def gpl_annot_url(gpl: str) -> str:
    """Return the GEO FTP URL of a platform's <GPL>.annot.gz file (directory stub: number without last 3 digits + 'nnn')."""
    num = gpl[3:]
    stub = "GPL" + (num[:-3] if len(num) > 3 else "")
    return f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{stub}nnn/{gpl}/annot/{gpl}.annot.gz"


# ----------------------------------------------------------------------------- series matrix
def _matrix_lines(path: Path) -> list[str]:
    """Read a gzipped GEO text file fully and return its lines (also used for annot.gz files)."""
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        return f.read().splitlines()


def read_series_meta(path: Path) -> pd.DataFrame:
    """Sample metadata from a GEO series matrix: one row per GSM.

    Columns: gsm, title, source, description, plus ch_<key> for every 'key: value'
    characteristics line (key lower-cased). Characteristics without ':' go to ch_raw_<i>.
    """
    single: dict[str, list[str]] = {}
    chars: list[list[str]] = []
    for line in _matrix_lines(path):
        if line.startswith("!series_matrix_table_begin"):
            break
        if not line.startswith("!Sample_"):
            continue
        parts = line.split("\t")
        key, vals = parts[0], [p.strip().strip('"') for p in parts[1:]]
        if key == "!Sample_characteristics_ch1":
            chars.append(vals)
        elif key not in single:
            single[key] = vals
    df = pd.DataFrame({
        "gsm": single["!Sample_geo_accession"],
        "title": single.get("!Sample_title"),
        "source": single.get("!Sample_source_name_ch1"),
        "description": single.get("!Sample_description", [""] * len(single["!Sample_geo_accession"])),
    })
    for i, vals in enumerate(chars):
        for j, v in enumerate(vals):
            if ":" in v:
                k, val = v.split(":", 1)
                df.loc[j, "ch_" + k.strip().lower()] = val.strip()
            elif v:
                df.loc[j, f"ch_raw_{i}"] = v
    return df


def read_series_matrix(path: Path) -> pd.DataFrame:
    """Expression table (ID_REF index, GSM columns) of a GEO series matrix."""
    lines = _matrix_lines(path)
    s = lines.index("!series_matrix_table_begin") + 1
    e = lines.index("!series_matrix_table_end")
    df = pd.read_csv(io.StringIO("\n".join(lines[s:e])), sep="\t", index_col=0)
    df.index = df.index.astype(str)
    return df.apply(pd.to_numeric, errors="coerce")


# ----------------------------------------------------------------------------- HGNC mapping
def hgnc_table() -> pd.DataFrame:
    """Return the HGNC complete set restricted to Approved genes, with upper-cased symbols (columns symbol, status, ensembl_gene_id, entrez_id)."""
    h = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["symbol", "status", "ensembl_gene_id", "entrez_id"])
    h = h[h["status"] == "Approved"].copy()
    h["symbol"] = h["symbol"].str.upper()
    return h


def ensembl_map() -> pd.Series:
    """Ensembl gene ID -> HGNC approved symbol; Ensembl IDs listed more than once are dropped (keep=False)."""
    h = hgnc_table().dropna(subset=["ensembl_gene_id"])
    h = h.drop_duplicates("ensembl_gene_id", keep=False)
    return h.set_index("ensembl_gene_id")["symbol"]


def entrez_map() -> pd.Series:
    """NCBI Entrez gene ID (string, any '.0' suffix removed) -> HGNC approved symbol; ambiguous IDs are dropped."""
    h = hgnc_table().dropna(subset=["entrez_id"])
    h["entrez_id"] = h["entrez_id"].str.replace(r"\.0$", "", regex=True)
    h = h.drop_duplicates("entrez_id", keep=False)
    return h.set_index("entrez_id")["symbol"]


def approved_symbols() -> set[str]:
    """Set of upper-cased HGNC approved gene symbols."""
    return set(hgnc_table()["symbol"])


def counts_ensembl_to_symbols(counts: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Rows indexed by Ensembl gene IDs (optionally 'ENSG...version' or 'ENSG..._SYMBOL').

    Maps to HGNC approved symbols, sums duplicates, returns integer counts.
    """
    ids = counts.index.astype(str).str.split("_").str[0].str.split(".").str[0]
    m = ensembl_map()
    sym = pd.Series(ids, index=range(len(ids))).map(m)
    keep = sym.notna().to_numpy()
    out = counts.iloc[keep].copy()
    out.index = sym[keep].to_numpy()
    out = out.groupby(level=0).sum()
    if not np.allclose(out.values, np.round(out.values)):
        raise ValueError("counts are not integers")
    out = out.round().astype("int64")
    out.index.name = "gene"
    info = {"n_input_ids": int(len(counts)), "n_mapped_ids": int(keep.sum()), "n_genes_out": int(len(out))}
    return out, info


def ncbi_counts_url(gse: str) -> str:
    """GEO/NCBI uniformly processed RNA-seq raw counts (GRCh38.p13, NCBI Gene IDs)."""
    return ("https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc="
            f"{gse}&format=file&file={gse}_raw_counts_GRCh38.p13_NCBI.tsv.gz")


def counts_entrez_to_symbols(counts: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Rows indexed by NCBI Gene (Entrez) IDs -> HGNC approved symbols, duplicates summed."""
    ids = pd.Series(counts.index.astype(str))
    sym = ids.map(entrez_map())
    keep = sym.notna().to_numpy()
    out = counts.iloc[keep].copy()
    out.index = sym[keep].to_numpy()
    out = out.groupby(level=0).sum()
    if not np.allclose(out.values, np.round(out.values)):
        raise ValueError("counts are not integers")
    out = out.round().astype("int64")
    out.index.name = "gene"
    info = {"n_input_ids": int(len(counts)), "n_mapped_ids": int(keep.sum()), "n_genes_out": int(len(out))}
    return out, info


def read_gpl_annot(path: Path) -> pd.DataFrame:
    """GEO annot.gz platform table with columns ID, Gene symbol, Gene ID (as strings)."""
    lines = _matrix_lines(path)
    start = next(i for i, l in enumerate(lines) if l.startswith("ID\t"))
    end = next((i for i, l in enumerate(lines) if l.startswith("!platform_table_end")), len(lines))
    df = pd.read_csv(io.StringIO("\n".join(lines[start:end])), sep="\t", dtype=str)
    df["ID"] = df["ID"].astype(str)
    return df


def probe_to_symbol(annot: pd.DataFrame) -> tuple[pd.Series, dict]:
    """Probe -> HGNC approved symbol.

    Probes annotated to several genes ('///') are dropped. The NCBI Gene ID is mapped through
    HGNC entrez_id; if that fails, the annotated symbol is kept only if it is itself an HGNC
    approved symbol.
    """
    a = annot[["ID", "Gene symbol", "Gene ID"]].copy()
    a = a.dropna(subset=["Gene symbol"])
    multi = a["Gene symbol"].str.contains("///") | a["Gene ID"].fillna("").str.contains("///")
    a = a[~multi]
    ent = entrez_map()
    appr = approved_symbols()
    by_id = a["Gene ID"].fillna("").str.strip().map(ent)
    by_sym = a["Gene symbol"].str.strip().str.upper()
    by_sym = by_sym.where(by_sym.isin(appr))
    sym = by_id.fillna(by_sym)
    s = pd.Series(sym.values, index=a["ID"].values).dropna()
    info = {"n_probes_annot": int(len(annot)), "n_multi_gene_dropped": int(multi.sum()),
            "n_probes_mapped": int(len(s))}
    return s, info


def microarray_to_genes(expr: pd.DataFrame, probe2sym: pd.Series, log_note: str | None = None
                        ) -> tuple[pd.DataFrame, str]:
    """Map probes to symbols (mean-collapse duplicates); log2(x+1) if values look non-log."""
    mx = float(np.nanmax(expr.values))
    if mx > 100:
        expr = np.log2(expr.clip(lower=0) + 1)
        scale = f"values were non-log (max {mx:.1f}); log2(x+1) applied"
    else:
        scale = log_note or f"log2 values as deposited (max {mx:.2f})"
    common = expr.index.intersection(probe2sym.index)
    e = expr.loc[common].copy()
    e.index = probe2sym.loc[common].values
    e = e.groupby(level=0).mean()
    e = e.dropna(how="all")
    e.index.name = "gene"
    return e, scale


# ----------------------------------------------------------------------------- writing
def write_outputs(out: Path, expr: pd.DataFrame, samples: pd.DataFrame, meta: dict, assay: str) -> None:
    """Validate and write expression.csv.gz, samples.csv and meta.json into out.

    samples must contain the six standard columns; label is 'case'/'control' and sex male/female/empty.
    Expression columns are reordered to match samples. assay 'rnaseq_counts' is written as-is, any other
    assay with 6 decimals. meta is updated in place (assay, group sizes, gene count) and must hold dataset_id.
    """
    samples = samples[["sample_id", "label", "sex", "age", "pair_id", "original_group"]].copy()
    assert samples["sample_id"].is_unique
    assert set(samples["label"]) <= {"case", "control"}
    assert set(samples["sex"].fillna("")) <= {"male", "female", ""}
    expr = expr[samples["sample_id"].tolist()]
    assert expr.index.is_unique
    assert not expr.index.isna().any()
    if assay == "rnaseq_counts":
        expr.to_csv(out / "expression.csv.gz", compression="gzip")
    else:
        expr.to_csv(out / "expression.csv.gz", compression="gzip", float_format="%.6f")
    samples.to_csv(out / "samples.csv", index=False)
    sx = samples["sex"].fillna("")
    meta.update({
        "assay": assay,
        "n_case": int((samples["label"] == "case").sum()),
        "n_control": int((samples["label"] == "control").sum()),
        "n_male": int((sx == "male").sum()),
        "n_female": int((sx == "female").sum()),
        "n_genes": int(expr.shape[0]),
    })
    with open(out / "meta.json", "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=2, ensure_ascii=False)
    print(f"{meta['dataset_id']}: {expr.shape[0]} genes x {expr.shape[1]} samples; "
          f"case={meta['n_case']} control={meta['n_control']} male={meta['n_male']} female={meta['n_female']}")


def norm_sex(v) -> str:
    """Normalise a sex value (m/male/man/men, f/female/woman/women) to 'male'/'female'; anything else, incl. NaN, to ''."""
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return ""
    s = str(v).strip().lower()
    if s in ("m", "male", "man", "men"):
        return "male"
    if s in ("f", "female", "woman", "women"):
        return "female"
    return ""
