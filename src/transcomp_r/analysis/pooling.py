"""Pooling of human cohorts, with optional ComBat batch correction.

EXPLORATORY helper (used by scripts/exploratory/combat_pooled_analysis.py).
Experiments A and B pool cohorts only with per-cohort z-scoring, which is
what the paper does before combining cohorts.

Per-cohort per-gene z-scoring is an implicit batch correction: it removes
additive cohort differences in gene means but not differences in scale.
This module compares three strategies:

    "zscore_per_cohort"  baseline; z-score each cohort, then concatenate
    "combat"             pooled log2 + ComBat (location and scale), then z-score
    "none"               pooled log2 without correction (negative control)
"""

from __future__ import annotations

import pandas as pd
from combat.pycombat import pycombat

from transcomp_r.data.geo import read_ncbi_counts
from transcomp_r.data.human import load_gene_annotation, load_subject_sheet
from transcomp_r.data.preprocessing import log2_filtered_genes_by_samples, zscore_genes_by_samples
from transcomp_r.data.registry import get_dataset

ORIGINAL_COHORTS = {
    "Chinese": "GSE111016",
    "Caucasian": "GSE111006",
    "AfroCaribbean": "GSE111010",
}
STRATEGIES = {"combat", "zscore_per_cohort", "none"}


def _log2_by_symbol(dataset_id: str) -> pd.DataFrame:
    """Raw counts -> filter -> log2(x+1) -> gene symbols (genes x samples).

    Stops before the z-score on purpose: ComBat must see the batch
    differences that per-cohort z-scoring would remove.
    """
    record = get_dataset(dataset_id)
    log2 = log2_filtered_genes_by_samples(read_ncbi_counts(record.path("counts")))
    symbols = log2.index.to_series().map(load_gene_annotation())
    log2 = log2.assign(_symbol=symbols.values).dropna(subset=["_symbol"])
    return log2.groupby("_symbol").mean(numeric_only=True)


def build_pooled_cohorts(strategy: str = "combat") -> tuple[pd.DataFrame, pd.Series, pd.Series]:
    """Pool the three original cohorts into one matrix.

    Returns (samples x genes, SA/C label per sample, cohort name per sample).
    """
    if strategy not in STRATEGIES:
        raise ValueError(f"Unknown strategy {strategy!r}; choose from {sorted(STRATEGIES)}")

    per_cohort: dict[str, pd.DataFrame] = {}
    labels: list[pd.Series] = []
    batches: list[pd.Series] = []
    for cohort, dataset_id in ORIGINAL_COHORTS.items():
        log2 = _log2_by_symbol(dataset_id)
        subjects = load_subject_sheet(get_dataset(dataset_id))
        shared = log2.columns.intersection(subjects.index)
        per_cohort[cohort] = log2[shared]
        labels.append(subjects.loc[shared, "group"].map({"yes": "SA", "no": "C"}))
        batches.append(pd.Series(cohort, index=shared))

    shared_genes = None
    for matrix in per_cohort.values():
        shared_genes = matrix.index if shared_genes is None else shared_genes.intersection(matrix.index)

    if strategy == "zscore_per_cohort":
        pooled = pd.concat([zscore_genes_by_samples(m.loc[shared_genes]) for m in per_cohort.values()], axis=1)
    else:
        pooled = pd.concat([m.loc[shared_genes] for m in per_cohort.values()], axis=1)

    condition = pd.concat(labels).loc[pooled.columns]
    batch = pd.concat(batches).loc[pooled.columns]

    if strategy == "combat":
        # Genes without variance inside any batch break ComBat; drop them.
        keep = pd.Series(True, index=pooled.index)
        for cohort in ORIGINAL_COHORTS:
            keep &= pooled.loc[:, (batch == cohort).values].std(axis=1, ddof=1) > 1e-8
        pooled = zscore_genes_by_samples(pycombat(pooled.loc[keep], batch.tolist()))

    return pooled.dropna().T, condition, batch
