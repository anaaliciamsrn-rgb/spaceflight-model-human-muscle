"""Fast synthetic-data tests of preprocessing, selection, GLM, nested CV,
PLS and statistics (no downloads needed)."""

import numpy as np
import pandas as pd
import pytest

from transcomp_r.analysis.nested_cv import nested_cv_auc
from transcomp_r.analysis.selection import glm_significance, lasso_logistic_selection
from transcomp_r.analysis.statistics import (
    bootstrap_auc_ci,
    hedges_g,
    per_component_tests,
    sign_test,
    two_sample_power,
)
from transcomp_r.analysis.supervised import fit_supervised_mouse_axes, variance_explained_by_axes
from transcomp_r.data.preprocessing import filter_log_zscore_genes_by_samples


def _scores(n: int = 60, signal: float = 1.2, seed: int = 0) -> tuple[pd.DataFrame, pd.Series]:
    rng = np.random.default_rng(seed)
    half = n // 2
    pc1 = np.concatenate([rng.normal(signal, 1, half), rng.normal(-signal, 1, half)])
    noise = rng.normal(0, 1, size=(n, 3))
    scores = pd.DataFrame({"PC1": pc1, "PC2": noise[:, 0], "PC3": noise[:, 1], "PC4": noise[:, 2]},
                          index=[f"S{i}" for i in range(n)])
    return scores, pd.Series(["SA"] * half + ["C"] * half, index=scores.index)


def test_preprocessing_filters_and_zscores() -> None:
    rng = np.random.default_rng(0)
    counts = pd.DataFrame(rng.integers(0, 500, size=(20, 6)), index=[f"G{i}" for i in range(20)])
    counts.iloc[0] = [0, 0, 0, 0, 0, 12]  # only one sample >= 10: must be removed
    scaled = filter_log_zscore_genes_by_samples(counts)
    assert "G0" not in scaled.index
    assert np.allclose(scaled.mean(axis=1), 0, atol=1e-10)
    assert np.allclose(scaled.std(axis=1, ddof=1), 1, atol=1e-10)


def test_lasso_and_glm_recover_planted_signal() -> None:
    scores, labels = _scores(n=30, signal=1.2)
    selection = lasso_logistic_selection(scores, labels, n_repeats=5, n_folds=3)
    assert "PC1" in selection.selected_pcs
    glm = glm_significance(scores, labels, selection.selected_pcs)
    assert glm.loc["PC1", "significant"]
    assert glm.loc["PC1", "n_case"] == 15 and glm.loc["PC1", "n_control"] == 15
    assert glm.loc["PC1", "or_ci_low"] < glm.loc["PC1", "odds_ratio"] < glm.loc["PC1", "or_ci_high"]


def test_glm_with_covariates_reports_only_components() -> None:
    scores, labels = _scores(n=40)
    # Random ages: an ordered covariate would perfectly separate the classes.
    covariates = pd.DataFrame({"age": np.random.default_rng(5).normal(70, 5, 40)}, index=scores.index)
    glm = glm_significance(scores, labels, ["PC1", "PC2"], covariates=covariates)
    assert list(glm.index) == ["PC1", "PC2"]


def test_nested_cv_detects_signal_and_is_at_chance_on_noise() -> None:
    scores, labels = _scores(signal=1.5)
    assert nested_cv_auc(scores, labels, n_repeats=2, lasso_repeats=5).auc_nested > 0.70
    rng = np.random.default_rng(1)
    noise = pd.DataFrame(rng.normal(size=(60, 4)), columns=[f"PC{i + 1}" for i in range(4)])
    noise_labels = pd.Series(["SA"] * 30 + ["C"] * 30, index=noise.index)
    assert nested_cv_auc(noise, noise_labels, n_repeats=2, lasso_repeats=5).auc_nested < 0.65


def test_pls_axes_shape_and_variance() -> None:
    rng = np.random.default_rng(2)
    x = pd.DataFrame(rng.normal(size=(12, 40)), columns=[f"G{i}" for i in range(40)])
    group = pd.Series(["Flight"] * 6 + ["GC"] * 6, index=x.index)
    axes = fit_supervised_mouse_axes(x, group, "Flight", n_components=3)
    assert axes.shape == (40, 3) and list(axes.columns) == ["LV1", "LV2", "LV3"]
    variance = variance_explained_by_axes(x, axes)
    assert (variance >= 0).all() and variance.sum() <= 1 + 1e-9


def test_effect_sizes_and_power() -> None:
    assert hedges_g(np.array([1.0, 2.0, 3.0]), np.array([1.0, 2.0, 3.0])) == pytest.approx(0.0)
    scores, labels = _scores(signal=1.0)
    tests = per_component_tests(scores, labels)
    assert tests.loc["PC1", "hedges_g"] > 1.0
    assert tests.loc["PC1", "hedges_g_ci_low"] < tests.loc["PC1", "hedges_g"]
    assert two_sample_power(0.8, 100, 100) > two_sample_power(0.8, 10, 10)


def test_bootstrap_auc_and_sign_test() -> None:
    y = np.array([0] * 20 + [1] * 20)
    score = np.concatenate([np.zeros(20), np.ones(20)])
    auc, low, high = bootstrap_auc_ci(y, score, n_resamples=100)
    assert auc == 1.0 and low == 1.0 and high == 1.0
    assert sign_test(6, 6) == pytest.approx(1 / 64)
