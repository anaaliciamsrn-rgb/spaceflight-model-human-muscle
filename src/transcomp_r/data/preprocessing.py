"""Count preprocessing shared by every dataset (mouse and human).

The same three steps used in the authors' R code are applied to every
cohort, original or new, so that differences between experiments cannot come
from preprocessing:

    1. low-count filter: keep genes with >= `min_count` reads in at least
       `min_samples` samples
    2. log2(count + pseudocount)
    3. per-gene z-score across the samples of ONE cohort (sample SD, ddof=1)

Step 3 is done within each cohort separately; it removes additive
cohort-level differences in gene means, which is why cohorts can later be
pooled without explicit batch correction.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from transcomp_r.utils.config import load_analysis_config


def _params() -> dict[str, float]:
    """Preprocessing thresholds from configs/analysis.yaml."""
    return load_analysis_config()["preprocessing"]


def filter_log_zscore_genes_by_samples(counts: pd.DataFrame) -> pd.DataFrame:
    """Preprocess a genes (rows) x samples (columns) count matrix.

    Returns the z-scored matrix in the same orientation. Genes with zero
    variance after filtering (z-score undefined) are dropped.
    """
    params = _params()
    keep = (counts >= params["min_count"]).sum(axis=1) >= params["min_samples"]
    log2 = np.log2(counts.loc[keep] + params["log_pseudocount"])
    centred = log2.sub(log2.mean(axis=1), axis=0)
    zscored = centred.div(log2.std(axis=1, ddof=params["zscore_ddof"]), axis=0)
    return zscored.replace([np.inf, -np.inf], np.nan).dropna(axis=0)


def filter_log_zscore_samples_by_genes(counts: pd.DataFrame) -> pd.DataFrame:
    """Same as `filter_log_zscore_genes_by_samples` for samples x genes input."""
    return filter_log_zscore_genes_by_samples(counts.T).T


def log2_filtered_genes_by_samples(counts: pd.DataFrame) -> pd.DataFrame:
    """Steps 1-2 only (no z-score); used where batch correction needs raw scale."""
    params = _params()
    keep = (counts >= params["min_count"]).sum(axis=1) >= params["min_samples"]
    return np.log2(counts.loc[keep] + params["log_pseudocount"])


def zscore_genes_by_samples(matrix: pd.DataFrame) -> pd.DataFrame:
    """Per-gene z-score of an already log-transformed genes x samples matrix."""
    ddof = _params()["zscore_ddof"]
    return matrix.sub(matrix.mean(axis=1), axis=0).div(matrix.std(axis=1, ddof=ddof), axis=0)


def collapse_duplicate_symbols(matrix: pd.DataFrame) -> pd.DataFrame:
    """Average rows that share a gene symbol (genes x samples input).

    Needed because several Entrez IDs (or Ensembl IDs) can map to one symbol,
    while the published loadings have one row per symbol.
    """
    return matrix.groupby(level=0).mean(numeric_only=True)
