"""Loaders for the exploratory mouse muscle-atrophy datasets.

EXPLORATORY ONLY -- these datasets are not part of Experiment A or B. They
are used by scripts/exploratory/ to compare spaceflight with other mouse
atrophy conditions in the mouse gene space (no ortholog mapping needed,
because both sides are mouse and use ENSMUSG identifiers).

    GSE237099  gastrocnemius, hindlimb unloading / reloading / control
    GSE305875  muscle of aged (28-month) mice, normal diet (NMA) vs neonatal
               overfeeding (OMA); all animals are old, so the contrast is
               "baseline" vs "accelerated" age-related atrophy, not young vs old
    GSE312514  gastrocnemius denervation time course (control and 1, 3, 5, 7,
               14 days after denervation)
"""

from __future__ import annotations

import gzip

import pandas as pd

from transcomp_r.utils.paths import RAW_DIR

DISEASE_DIR = RAW_DIR / "mouse_disease"
FEATURECOUNTS_METADATA = ("Chr", "Start", "End", "Strand", "Length")


def load_gse237099_counts() -> tuple[pd.DataFrame, pd.Series]:
    """Hindlimb unloading / reloading (featureCounts output).

    Returns (samples x ENSMUSG counts, group label per sample).
    """
    path = DISEASE_DIR / "GSE237099_featureCounts.txt.gz"
    with gzip.open(path, "rt") as handle:
        raw = pd.read_csv(handle, sep="\t", skiprows=1, index_col=0)
    sample_columns = [column for column in raw.columns if column not in FEATURECOUNTS_METADATA]
    counts = raw[sample_columns]

    def to_group(column: str) -> str:
        """Map a featureCounts column name to its experimental group."""
        if column.startswith("Control"):
            return "Control"
        if column.startswith("Reloading"):
            return "Reloading"
        return "Unloading"

    group = pd.Series({column: to_group(column) for column in sample_columns}, name="group")
    return counts.T, group


def load_gse305875_counts() -> tuple[pd.DataFrame, pd.Series]:
    """Aged mice, normal diet (NMA) vs neonatal overfeeding (OMA).

    The rNMA / rOMA groups (a separate faecal-transplant arm) are excluded.
    """
    path = DISEASE_DIR / "GSE305875_rawcounts.csv.gz"
    with gzip.open(path, "rt") as handle:
        raw = pd.read_csv(handle, index_col=0)
    keep = [column for column in raw.columns if column.startswith(("NMA", "OMA"))]
    group = pd.Series(
        {column: ("Aged_NormalFed" if column.startswith("NMA") else "Aged_Overfed") for column in keep},
        name="group",
    )
    return raw[keep].T, group


def load_gse312514_counts() -> tuple[pd.DataFrame, pd.Series, pd.Series]:
    """Denervation time course: control (CK) and 1, 3, 5, 7, 14 days (n = 4 each).

    The file holds TPM and raw counts side by side; the raw counts (`*_count`
    columns) are used to match the modality of the other datasets.

    Returns (samples x ENSMUSG counts, group per sample, day per sample).
    """
    path = DISEASE_DIR / "GSE312514_Processed_data_files.csv.gz"
    with gzip.open(path, "rt", errors="replace") as handle:
        raw = pd.read_csv(handle).set_index("id")
    count_columns = [column for column in raw.columns if column.endswith("_count")]
    counts = raw[count_columns].copy()
    counts.columns = [column.replace("_count", "") for column in count_columns]

    def parse(column: str) -> tuple[str, int]:
        """Return (group label, day after denervation) for a column; control columns start with 'CK' and get day 0."""
        if column.startswith("CK"):
            return "Control", 0
        day = int(column.split("-")[0].replace("DPD", ""))
        return f"Denervation_d{day}", day

    parsed = {column: parse(column) for column in counts.columns}
    group = pd.Series({column: label for column, (label, _) in parsed.items()}, name="group")
    day = pd.Series({column: value for column, (_, value) in parsed.items()}, name="day")
    return counts.T, group, day
