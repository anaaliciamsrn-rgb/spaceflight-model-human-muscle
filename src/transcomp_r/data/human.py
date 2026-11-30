"""Human sarcopenia cohorts: loading, labelling and preprocessing.

Every cohort -- the three used by Ball et al. (2026) and the two new ones --
goes through exactly the same preprocessing (data/preprocessing.py) and ends
in the same representation: a `HumanCohort` with a samples x gene-symbol
z-scored matrix and a per-sample metadata table whose `group` column holds the
group label as written in the public record.

Only the *reading* step differs between cohorts, because the files differ:

    ncbi_entrez_counts  NCBI-generated raw counts indexed by Entrez GeneID,
                        labels from the subject sheets distributed with the
                        authors' code (GSE111016, GSE111006, GSE111010)
    gse226151           author-supplied counts indexed by gene symbol, labels
                        from the GEO series matrix ("disease state")
    gse167186           author-supplied counts indexed by gene symbol, labels
                        from the GEO series matrix ("group")
"""

from __future__ import annotations

import re
from dataclasses import dataclass

import pandas as pd

from transcomp_r.data.geo import read_ncbi_counts, read_series_matrix_characteristics
from transcomp_r.data.preprocessing import (
    collapse_duplicate_symbols,
    filter_log_zscore_genes_by_samples,
)
from transcomp_r.data.registry import DatasetRecord, get_dataset, published_artifacts
from transcomp_r.utils.paths import RAW_DIR

# Binary labels used by every statistical function in the package.
CASE = "SA"
CONTROL = "C"

LOW_MASS_COLUMN = "Low muscle mass"
LOW_STRENGTH_COLUMN = "Low muscle strength and/or low physical performance"


@dataclass(frozen=True)
class HumanCohort:
    """A preprocessed human cohort.

    expression  samples x gene symbols (upper case), z-scored per gene over the
                samples that were preprocessed together
    metadata    one row per *analysable* sample (index = GSM accession) with at
                least the columns `group`, `age` and `sex`
    """

    dataset_id: str
    expression: pd.DataFrame
    metadata: pd.DataFrame

    def groups(self) -> pd.Series:
        """Group label of every sample."""
        return self.metadata["group"]

    def binary(self, case_group: str, control_group: str) -> tuple[pd.DataFrame, pd.Series]:
        """Expression and SA/C labels for one case-vs-control comparison.

        Samples belonging to any other group are dropped. Raises if either
        group is empty, so a typo in a label can never silently produce an
        empty comparison.
        """
        groups = self.groups()
        keep = groups.isin([case_group, control_group])
        if (groups == case_group).sum() == 0 or (groups == control_group).sum() == 0:
            raise ValueError(
                f"{self.dataset_id}: group {case_group!r} or {control_group!r} not found; "
                f"available groups: {sorted(groups.unique())}"
            )
        samples = groups.index[keep]
        labels = groups.loc[samples].map({case_group: CASE, control_group: CONTROL})
        labels.name = "label"
        return self.expression.loc[samples], labels


def registry_group_value(label: str) -> str:
    """Extract the value from a registry label of the form 'key: value'."""
    return label.split(": ", 1)[1] if ": " in label else label


def primary_comparison(record: DatasetRecord) -> tuple[str, str]:
    """(case group, control group) values for the registry's main contrast."""
    return registry_group_value(record.experimental_group), registry_group_value(record.control_group)


# ---------------------------------------------------------------------------
# Readers (one per file format)
# ---------------------------------------------------------------------------

def load_gene_annotation() -> pd.Series:
    """NCBI GeneID (str) -> gene symbol (upper case), from the authors' table."""
    path = RAW_DIR / published_artifacts()["gene_annotation"]["file"]
    if not path.exists():
        raise FileNotFoundError(f"{path} not found; run scripts/download_data.py first.")
    table = pd.read_csv(path, dtype={"GeneID": str})
    table["Symbol"] = table["Symbol"].astype(str).str.upper()
    return table.set_index("GeneID")["Symbol"]


def load_subject_sheet(record: DatasetRecord, exclude_partial: bool = True) -> pd.DataFrame:
    """Labels for the three original cohorts from the authors' subject sheets.

    exclude_partial reproduces the authors' code (MouseHuman_SpaceExploration.Rmd,
    lines 1356-1367): subjects with exactly ONE of the two sarcopenia criteria
    (low muscle mass only, or low strength/performance only) are relabelled
    and dropped; (yes, yes) and (no, no) keep their label. Only GSE111006 and
    GSE111010 have these columns. Result: 4 SA / 28 C and 9 SA / 14 C, the
    sample sizes reported in the paper.
    """
    sheet = pd.read_csv(record.path("subjects"), encoding="utf-8-sig")
    metadata = pd.DataFrame({
        "group": sheet["Sarcopenia status"].astype(str).str.strip().values,
        "age": sheet["Characteristics"].str.extract(r"age \(yr\): (\d+)")[0].astype(float).values,
        "sex": sheet["Sex"].astype(str).str.lower().values,
    }, index=pd.Index(sheet["Accession"], name="sample_id"))
    if exclude_partial and {LOW_MASS_COLUMN, LOW_STRENGTH_COLUMN} <= set(sheet.columns):
        partial = (sheet[LOW_MASS_COLUMN] == "yes") ^ (sheet[LOW_STRENGTH_COLUMN] == "yes")
        metadata = metadata.loc[~partial.values]
    return metadata


def _read_ncbi_cohort(record: DatasetRecord) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Read an NCBI-generated count table (Entrez GeneID x GSM) and the subject sheet of a cohort."""
    counts = read_ncbi_counts(record.path("counts"))  # Entrez GeneID x GSM
    return counts, load_subject_sheet(record)


def _series_metadata(record: DatasetRecord, group_key: str) -> pd.DataFrame:
    """Group, age, sex and title per sample from a GEO series matrix, minus the groups the registry excludes."""
    table = read_series_matrix_characteristics(record.path("series_matrix"))
    sex = table["Sex"] if "Sex" in table else pd.Series(pd.NA, index=table.index)
    metadata = pd.DataFrame({
        "group": table[group_key].values,
        "age": pd.to_numeric(table["age"], errors="coerce").values,
        "sex": sex.astype("string").str.lower().values,
        "title": table["title"].values,
    }, index=pd.Index(table["gsm"], name="sample_id"))
    excluded = {registry_group_value(label) for label in record.excluded_groups}
    return metadata[~metadata["group"].isin(excluded)]


def _read_gse226151(record: DatasetRecord) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Read GSE226151 counts and map the matrix columns (e.g. 'HA_1') to GSM ids through the sample titles."""
    counts = pd.read_csv(record.path("counts"), sep="\t", index_col=0)
    metadata = _series_metadata(record, "disease state")

    # GEO titles look like "Skeletal muscle, HA 01"; matrix columns like "HA_1".
    def title_to_column(title: str) -> str:
        """Turn a GEO title such as 'Skeletal muscle, HA 01' into the matrix column name 'HA_1'."""
        match = re.search(r"\b(HA|PS|S)\s+0*(\d+)$", title)
        if match is None:
            raise ValueError(f"Unexpected GSE226151 sample title: {title!r}")
        return f"{match.group(1)}_{int(match.group(2))}"

    column_to_gsm = {title_to_column(title): gsm for gsm, title in metadata["title"].items()}
    if set(column_to_gsm) != set(counts.columns):
        raise ValueError("GSE226151: count-matrix columns do not match series-matrix titles.")
    counts = counts.rename(columns=column_to_gsm)
    return counts, metadata


def _read_gse167186(record: DatasetRecord) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Read GSE167186 counts and rename the columns from sample titles to GSM ids."""
    counts = pd.read_csv(record.path("counts"), index_col=0)
    table = read_series_matrix_characteristics(record.path("series_matrix"))
    title_to_gsm = dict(zip(table["title"], table["gsm"]))
    if set(title_to_gsm) != set(counts.columns):
        raise ValueError("GSE167186: count-matrix columns do not match series-matrix titles.")
    counts = counts.rename(columns=title_to_gsm)
    metadata = _series_metadata(record, "group")
    return counts, metadata


READERS = {
    "ncbi_entrez_counts": _read_ncbi_cohort,
    "gse226151": _read_gse226151,
    "gse167186": _read_gse167186,
}


# ---------------------------------------------------------------------------
# Public entry point
# ---------------------------------------------------------------------------

def load_cohort(dataset_id: str, restrict_to_groups: list[str] | None = None) -> HumanCohort:
    """Read, preprocess and label one human cohort from the registry.

    By default the per-gene z-score is computed over ALL samples of the series
    (including samples that are later excluded from a comparison), which is
    the order of operations in the authors' code. `restrict_to_groups` keeps
    only the listed groups BEFORE preprocessing; it exists solely for the
    explicitly labelled sensitivity analysis of Experiment B.
    """
    record = get_dataset(dataset_id)
    if record.loader not in READERS:
        raise ValueError(f"{dataset_id} has no human-cohort loader (loader={record.loader!r}).")
    counts, metadata = READERS[record.loader](record)

    if restrict_to_groups is not None:
        metadata = metadata[metadata["group"].isin(restrict_to_groups)]
        counts = counts[[sample for sample in counts.columns if sample in metadata.index]]

    if record.loader == "ncbi_entrez_counts":
        # Original order: z-score on Entrez rows, then map to symbols.
        zscored = filter_log_zscore_genes_by_samples(counts)
        symbols = zscored.index.to_series().map(load_gene_annotation())
        zscored = zscored.assign(_symbol=symbols.values).dropna(subset=["_symbol"])
        by_symbol = zscored.groupby("_symbol").mean(numeric_only=True)
    else:
        # Author-supplied matrices are already symbol-indexed; symbols are
        # upper-cased to match Q_mouse (e.g. C1orf112 -> C1ORF112).
        counts.index = counts.index.astype(str).str.upper()
        by_symbol = collapse_duplicate_symbols(filter_log_zscore_genes_by_samples(counts))

    expression = by_symbol.T
    expression.index.name = "sample_id"
    analysable = expression.index.intersection(metadata.index)
    return HumanCohort(
        dataset_id=dataset_id,
        expression=expression.loc[analysable],
        metadata=metadata.loc[analysable].drop(columns=["title"], errors="ignore"),
    )


def load_binary_cohort(dataset_id: str) -> tuple[pd.DataFrame, pd.Series]:
    """Expression and SA/C labels for the registry's primary comparison."""
    record = get_dataset(dataset_id)
    case, control = primary_comparison(record)
    return load_cohort(dataset_id).binary(case, control)
