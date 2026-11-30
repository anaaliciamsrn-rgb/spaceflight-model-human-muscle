"""Mouse reference dataset (OSD-103, quadriceps, spaceflight vs ground).

Builds the mouse expression matrix in human ortholog symbols, which is the
state of the data in the authors' R code right after the `orthogene` step and
therefore the correct starting point for re-deriving the mouse PCA.
"""

from __future__ import annotations

import pandas as pd

from transcomp_r.data.orthologs import convert_mouse_ensembl_to_human_symbol
from transcomp_r.data.preprocessing import filter_log_zscore_samples_by_genes
from transcomp_r.data.registry import get_dataset

FLIGHT = "Flight"
GROUND = "Ground Control"


def load_osd103_counts() -> tuple[pd.DataFrame, pd.Series]:
    """Raw OSD-103 counts as samples x genes (ENSMUSG) plus the group label.

    Group labels are parsed from the sample names, which encode the condition
    as "_FLT_" (flight) or "_GC_" (ground control).
    """
    record = get_dataset("OSD-103")
    raw = pd.read_csv(record.path("counts"), index_col=0)  # genes x samples
    group = pd.Series(
        [FLIGHT if "_FLT_" in name else GROUND for name in raw.columns],
        index=raw.columns, name="group",
    )
    return raw.T, group


def preprocess_mouse_counts(counts: pd.DataFrame) -> pd.DataFrame:
    """Low-count filter, log2(x+1) and per-gene z-score for samples x genes counts."""
    return filter_log_zscore_samples_by_genes(counts)


def to_human_symbols(scaled: pd.DataFrame) -> pd.DataFrame:
    """Rename ENSMUSG columns to human ortholog symbols (one-to-one only).

    Several Ensembl IDs can map to the same human symbol; their z-scores are
    averaged so that each symbol appears once.
    """
    mapping = convert_mouse_ensembl_to_human_symbol(scaled.columns)
    usable = scaled[[column for column in scaled.columns if column in mapping.index]].copy()
    usable.columns = [mapping[column] for column in usable.columns]
    return usable.T.groupby(level=0).mean().T


def build_mouse_matrix_in_human_symbols() -> tuple[pd.DataFrame, pd.Series]:
    """Preprocessed OSD-103 in human ortholog symbols.

    Returns (samples x human symbols, Flight / Ground Control label per sample).
    """
    counts, group = load_osd103_counts()
    return to_human_symbols(preprocess_mouse_counts(counts)), group
