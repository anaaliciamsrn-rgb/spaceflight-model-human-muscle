"""Tests of the cross-cohort heterogeneity statistics and the selection rule."""

import numpy as np
import pandas as pd
import pytest

from transcomp_r.analysis.heterogeneity import (
    hedges_g_variance,
    interaction_lrt,
    random_effects_meta,
)
from transcomp_r.analysis.selection import lasso_logistic_selection


def test_meta_analysis_of_identical_effects_is_homogeneous() -> None:
    result = random_effects_meta(np.array([0.5, 0.5, 0.5]), np.array([0.04, 0.05, 0.06]))
    assert result.pooled == pytest.approx(0.5)
    assert result.q_statistic == pytest.approx(0.0)
    assert result.i_squared == 0.0
    assert result.tau_squared == 0.0


def test_meta_analysis_detects_opposite_effects() -> None:
    result = random_effects_meta(np.array([1.0, -1.0, 1.0, -1.0]), np.full(4, 0.02))
    assert result.q_p_value < 0.001
    assert result.i_squared > 0.9
    assert abs(result.pooled) < 0.2


def test_meta_analysis_matches_inverse_variance_formula_without_heterogeneity() -> None:
    effects, variances = np.array([0.2, 0.4]), np.array([0.1, 0.1])
    result = random_effects_meta(effects, variances)
    assert result.pooled == pytest.approx(0.3)
    assert result.std_err == pytest.approx(np.sqrt(1 / 20))


def test_hedges_g_variance_shrinks_with_sample_size() -> None:
    assert hedges_g_variance(0.5, 100, 100) < hedges_g_variance(0.5, 10, 10)


def _two_cohorts(effect_a: float, effect_b: float, seed: int = 0) -> tuple[pd.DataFrame, pd.Series, pd.Series]:
    rng = np.random.default_rng(seed)
    frames, labels, cohorts = [], [], []
    for name, effect in (("A", effect_a), ("B", effect_b)):
        y = np.array([1] * 60 + [0] * 60)
        pc = rng.normal(0, 1, 120) + effect * (y - 0.5) * 2
        index = [f"{name}{i}" for i in range(120)]
        frames.append(pd.DataFrame({"PC1": pc}, index=index))
        labels.append(pd.Series(np.where(y == 1, "SA", "C"), index=index))
        cohorts.append(pd.Series(name, index=index))
    return pd.concat(frames), pd.concat(labels), pd.concat(cohorts)


def test_interaction_lrt_flags_opposite_associations() -> None:
    scores, labels, cohort = _two_cohorts(1.0, -1.0)
    assert interaction_lrt(scores, labels, cohort, ["PC1"])["p_value"] < 0.001


def test_interaction_lrt_is_quiet_for_shared_association() -> None:
    scores, labels, cohort = _two_cohorts(1.0, 1.0)
    assert interaction_lrt(scores, labels, cohort, ["PC1"])["p_value"] > 0.05


def test_selection_rule_is_at_least_half_like_the_authors_code() -> None:
    """The authors select components with non_zero_count > 9 of 20, i.e. >= 10."""
    rng = np.random.default_rng(3)
    scores = pd.DataFrame(rng.normal(size=(30, 2)), columns=["PC1", "PC2"])
    labels = pd.Series(["SA"] * 15 + ["C"] * 15)
    result = lasso_logistic_selection(scores, labels, n_repeats=4, n_folds=3)
    expected = [pc for pc in scores.columns if result.frequency[pc] >= 2]
    assert result.selected_pcs == expected
