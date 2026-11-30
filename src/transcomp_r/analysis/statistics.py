"""Effect sizes, non-parametric tests, AUC confidence intervals and power.

Every comparison reported by Experiments A and B carries the test statistic,
the p-value, an effect size and the sample sizes, so that a non-significant
result can be distinguished from an underpowered one.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.power import TTestIndPower

from transcomp_r.data.human import CASE, CONTROL


def hedges_g(case: np.ndarray, control: np.ndarray) -> float:
    """Bias-corrected standardised mean difference (case - control)."""
    n1, n2 = len(case), len(control)
    pooled = np.sqrt(((n1 - 1) * np.var(case, ddof=1) + (n2 - 1) * np.var(control, ddof=1)) / (n1 + n2 - 2))
    if pooled == 0:
        return float("nan")
    correction = 1 - 3 / (4 * (n1 + n2) - 9)
    return float(correction * (np.mean(case) - np.mean(control)) / pooled)


def hedges_g_ci(g: float, n1: int, n2: int, level: float = 0.95) -> tuple[float, float]:
    """Normal-approximation confidence interval for Hedges' g."""
    se = np.sqrt((n1 + n2) / (n1 * n2) + g ** 2 / (2 * (n1 + n2)))
    z = stats.norm.ppf(0.5 + level / 2)
    return float(g - z * se), float(g + z * se)


def per_component_tests(scores: pd.DataFrame, labels: pd.Series) -> pd.DataFrame:
    """Univariate case-vs-control comparison of every component.

    Columns: means, Welch t and p, Mann-Whitney U and p, rank-biserial
    correlation, Hedges' g with 95 % CI, and the group sizes.
    """
    rows = []
    case_mask = (labels == CASE).values
    control_mask = (labels == CONTROL).values
    for component in scores.columns:
        case = scores.loc[case_mask, component].values
        control = scores.loc[control_mask, component].values
        welch = stats.ttest_ind(case, control, equal_var=False)
        mann_whitney = stats.mannwhitneyu(case, control, alternative="two-sided")
        g = hedges_g(case, control)
        low, high = hedges_g_ci(g, len(case), len(control))
        rows.append({
            "component": component,
            "mean_case": case.mean(), "mean_control": control.mean(),
            "welch_t": welch.statistic, "welch_p": welch.pvalue,
            "mannwhitney_u": mann_whitney.statistic, "mannwhitney_p": mann_whitney.pvalue,
            "rank_biserial": 1 - 2 * mann_whitney.statistic / (len(case) * len(control)),
            "hedges_g": g, "hedges_g_ci_low": low, "hedges_g_ci_high": high,
            "n_case": len(case), "n_control": len(control),
        })
    return pd.DataFrame(rows).set_index("component")


def add_multiple_testing(table: pd.DataFrame, p_column: str, method: str = "fdr_bh") -> pd.DataFrame:
    """Append a Benjamini-Hochberg (default) adjusted p-value column."""
    adjusted = multipletests(table[p_column].values, method=method)[1]
    return table.assign(**{f"{p_column}_{method}": adjusted})


def bootstrap_auc_ci(
    y_true: np.ndarray, y_score: np.ndarray, n_resamples: int = 2000, seed: int = 0,
    level: float = 0.95,
) -> tuple[float, float, float]:
    """AUC and percentile bootstrap CI (resampling subjects, stratified by class)."""
    y_true = np.asarray(y_true)
    y_score = np.asarray(y_score)
    auc = roc_auc_score(y_true, y_score)
    rng = np.random.default_rng(seed)
    positives, negatives = np.where(y_true == 1)[0], np.where(y_true == 0)[0]
    resampled = []
    for _ in range(n_resamples):
        index = np.concatenate([rng.choice(positives, len(positives)), rng.choice(negatives, len(negatives))])
        resampled.append(roc_auc_score(y_true[index], y_score[index]))
    tail = (1 - level) / 2 * 100
    return float(auc), float(np.percentile(resampled, tail)), float(np.percentile(resampled, 100 - tail))


def auc_permutation_p(y_true: np.ndarray, y_score: np.ndarray) -> float:
    """Two-sided p-value for AUC != 0.5 via the Mann-Whitney U test."""
    y_true = np.asarray(y_true)
    y_score = np.asarray(y_score)
    return float(stats.mannwhitneyu(y_score[y_true == 1], y_score[y_true == 0],
                                    alternative="two-sided").pvalue)


def transfer_scores(
    train_scores: pd.DataFrame, train_labels: pd.Series,
    test_scores: pd.DataFrame, components: list[str],
) -> np.ndarray:
    """Fit a logistic model on one cohort and return probabilities on another.

    The model is unpenalised in spirit (very weak L2, C = 1e6) to mirror the
    GLM, with scores standardised on the training cohort only.
    """
    scaler = StandardScaler().fit(train_scores[components])
    model = LogisticRegression(C=1e6, max_iter=10_000)
    model.fit(scaler.transform(train_scores[components]), (train_labels == CASE).astype(int))
    return model.predict_proba(scaler.transform(test_scores[components]))[:, 1]


def sign_test(n_concordant: int, n_total: int) -> float:
    """One-sided binomial p-value for >= n_concordant same-sign effects out of n_total."""
    if n_total == 0:
        return float("nan")
    return float(stats.binomtest(n_concordant, n_total, 0.5, alternative="greater").pvalue)


def two_sample_power(effect_size: float, n_case: int, n_control: int, alpha: float = 0.05) -> float:
    """Power of a two-sided two-sample t-test to detect `effect_size` (Cohen's d)."""
    if n_case < 2 or n_control < 2 or not np.isfinite(effect_size):
        return float("nan")
    return float(TTestIndPower().power(effect_size=abs(effect_size), nobs1=n_case,
                                       ratio=n_control / n_case, alpha=alpha))


def ttest_by_component(
    scores: pd.DataFrame, group: pd.Series, group_a: str, group_b: str
) -> pd.DataFrame:
    """Student t-test (group_a vs group_b) for every column of `scores`.

    Used by the exploratory mouse-condition comparisons, where groups are
    arbitrary labels rather than SA/C.
    """
    rows = []
    for component in scores.columns:
        a = scores.loc[group.values == group_a, component]
        b = scores.loc[group.values == group_b, component]
        result = stats.ttest_ind(a, b)
        rows.append({
            "component": component,
            f"mean_{group_a}": a.mean(),
            f"mean_{group_b}": b.mean(),
            "t": result.statistic,
            "p_value": result.pvalue,
            "significant": result.pvalue < 0.05,
        })
    return pd.DataFrame(rows).set_index("component")
