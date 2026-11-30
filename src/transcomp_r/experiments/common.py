"""Helpers shared by Experiments A and B.

Both experiments call exactly these functions, so the two cannot differ in
how a cohort is projected or how a fixed set of components is tested.
"""

from __future__ import annotations

import json
import platform
from dataclasses import dataclass
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import numpy as np
import pandas as pd

from transcomp_r.analysis.selection import glm_significance
from transcomp_r.analysis.statistics import (
    auc_permutation_p,
    bootstrap_auc_ci,
    per_component_tests,
    transfer_scores,
)
from transcomp_r.analysis.transcomp import project_onto_loadings, shared_gene_count
from transcomp_r.data.human import CASE, CONTROL, load_cohort, primary_comparison
from transcomp_r.data.registry import get_dataset
from transcomp_r.utils.config import load_analysis_config


@dataclass(frozen=True)
class ProjectedCohort:
    """Projected scores and SA/C labels of one cohort for one comparison."""

    dataset_id: str
    comparison: str          # e.g. "sarcopenia vs healthy aged"
    scores: pd.DataFrame     # samples x PC1..PC7
    labels: pd.Series        # "SA" (case group) / "C" (control group)
    metadata: pd.DataFrame   # group, age, sex for the same samples
    genes_shared: int        # genes used in the projection

    @property
    def n_case(self) -> int:
        """Number of case (sarcopenia) samples."""
        return int((self.labels == CASE).sum())

    @property
    def n_control(self) -> int:
        """Number of control samples."""
        return int((self.labels == CONTROL).sum())


def project_cohort(
    dataset_id: str,
    q_mouse: pd.DataFrame,
    case_group: str | None = None,
    control_group: str | None = None,
    restrict_preprocessing: bool = False,
) -> ProjectedCohort:
    """Load, preprocess and project one cohort onto the mouse loadings.

    Without explicit groups the registry's primary comparison is used.
    `restrict_preprocessing=True` z-scores only the two compared groups; it is
    used solely in the labelled sensitivity analysis.
    """
    record = get_dataset(dataset_id)
    default_case, default_control = primary_comparison(record)
    case_group = case_group or default_case
    control_group = control_group or default_control
    cohort = load_cohort(
        dataset_id,
        restrict_to_groups=[case_group, control_group] if restrict_preprocessing else None,
    )
    expression, labels = cohort.binary(case_group, control_group)
    return ProjectedCohort(
        dataset_id=dataset_id,
        comparison=f"{case_group} vs {control_group}",
        scores=project_onto_loadings(expression, q_mouse),
        labels=labels,
        metadata=cohort.metadata.loc[labels.index],
        genes_shared=shared_gene_count(expression, q_mouse),
    )


def fixed_component_glm(cohort: ProjectedCohort, components: list[str]) -> pd.DataFrame:
    """GLM of case status on a FIXED component set (no re-selection)."""
    table = glm_significance(cohort.scores, cohort.labels, components)
    return table.assign(dataset_id=cohort.dataset_id, comparison=cohort.comparison,
                        model="+".join(components), genes_shared=cohort.genes_shared)


def component_tests(cohort: ProjectedCohort) -> pd.DataFrame:
    """Univariate tests (Welch, Mann-Whitney, Hedges' g) for every component."""
    return per_component_tests(cohort.scores, cohort.labels).assign(
        dataset_id=cohort.dataset_id, comparison=cohort.comparison)


def pool(cohorts: list[ProjectedCohort], name: str) -> ProjectedCohort:
    """Concatenate projected cohorts.

    Each cohort was z-scored per gene on its own before projection (as in
    the paper), so cohort-level gene means are already removed.
    """
    return ProjectedCohort(
        dataset_id=name,
        comparison="pooled: " + ", ".join(f"{c.dataset_id} ({c.comparison})" for c in cohorts),
        scores=pd.concat([c.scores for c in cohorts]),
        labels=pd.concat([c.labels for c in cohorts]),
        metadata=pd.concat([c.metadata.assign(dataset_id=c.dataset_id) for c in cohorts]),
        genes_shared=min(c.genes_shared for c in cohorts),
    )


def transfer_auc(
    train: ProjectedCohort, test: ProjectedCohort, components: list[str], seed: int
) -> dict[str, float]:
    """AUC of a logistic model fitted on `train` and applied unchanged to `test`."""
    n_resamples = load_analysis_config()["extension"]["bootstrap_resamples"]
    probabilities = transfer_scores(train.scores, train.labels, test.scores, components)
    y_true = (test.labels == CASE).astype(int).values
    auc, low, high = bootstrap_auc_ci(y_true, probabilities, n_resamples=n_resamples, seed=seed)
    return {
        "train": train.dataset_id, "test": test.dataset_id,
        "components": "+".join(components),
        "auc": auc, "auc_ci_low": low, "auc_ci_high": high,
        "auc_p_mannwhitney": auc_permutation_p(y_true, probabilities),
        "n_case": test.n_case, "n_control": test.n_control,
    }


def cohort_summary(cohort: ProjectedCohort) -> dict[str, object]:
    """Descriptive row for the cohort table (sizes, age, sex, gene coverage)."""
    meta = cohort.metadata
    case = cohort.labels == CASE
    record = get_dataset(cohort.dataset_id)
    return {
        "dataset_id": cohort.dataset_id,
        "role": record.role,
        "original_paper_dataset": record.original_paper_dataset,
        "comparison": cohort.comparison,
        "n_case": cohort.n_case,
        "n_control": cohort.n_control,
        "age_mean_case": float(meta.loc[case.values, "age"].mean()),
        "age_mean_control": float(meta.loc[~case.values, "age"].mean()),
        # NaN when the public record does not state sex (GSE167186).
        "female_fraction": float((meta["sex"] == "female").mean()) if meta["sex"].notna().all() else float("nan"),
        "genes_shared_with_q_mouse": cohort.genes_shared,
    }


def write_run_metadata(directory: Path, extra: dict[str, object]) -> None:
    """Record software versions and the analysis configuration next to results.

    No timestamp is written so that re-running produces identical files.
    """
    packages = {}
    for name in ("numpy", "pandas", "scipy", "scikit-learn", "statsmodels", "matplotlib", "pyyaml"):
        try:
            packages[name] = version(name)
        except PackageNotFoundError:
            packages[name] = "not installed"
    payload = {
        "python": platform.python_version(),
        "packages": packages,
        "analysis_config": load_analysis_config(),
        **extra,
    }
    (directory / "run_metadata.json").write_text(json.dumps(payload, indent=2, default=str), encoding="utf-8")


def sign_label(value: float) -> str:
    """'+' / '-' / '0' for a coefficient."""
    return "+" if value > 0 else "-" if value < 0 else "0"


def round_frame(frame: pd.DataFrame, digits: int = 6) -> pd.DataFrame:
    """Round floating columns for stable, diff-friendly CSV output."""
    floats = frame.select_dtypes(include=[np.floating]).columns
    return frame.assign(**{column: frame[column].round(digits) for column in floats})
