"""Statistics for comparing component associations ACROSS cohorts.

These functions answer two questions raised after Experiment B:

1. Are the components that discriminate sarcopenia the same in every cohort,
   or do they differ? (formal heterogeneity tests)
2. Is there any component whose association is consistent across cohorts,
   i.e. a candidate "translatable" component other than the paper's?

Methods
-------
random_effects_meta     DerSimonian-Laird random-effects meta-analysis of a
                        per-cohort effect size (Hedges' g), with Cochran's Q
                        test of heterogeneity, I^2 and tau^2.
interaction_lrt         likelihood-ratio test of a cohort x component
                        interaction in a pooled logistic model: does the
                        component-sarcopenia association differ by cohort?
selection_stability     stability selection: the repeated-LASSO procedure is
                        run on many random subsamples of one cohort; the
                        fraction of subsamples in which each component is
                        selected estimates its selection probability.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

from transcomp_r.analysis.selection import lasso_logistic_selection
from transcomp_r.data.human import CASE


@dataclass(frozen=True)
class MetaResult:
    """Pooled effect of one component with its CI and heterogeneity statistics (Q, I-squared, tau-squared)."""
    pooled: float
    std_err: float
    ci_low: float
    ci_high: float
    z: float
    p_value: float
    q_statistic: float
    q_p_value: float
    i_squared: float
    tau_squared: float
    n_studies: int


def random_effects_meta(effects: np.ndarray, variances: np.ndarray) -> MetaResult:
    """DerSimonian-Laird random-effects pooling of independent effect sizes.

    Cochran's Q tests the null hypothesis that all cohorts share one true
    effect; I^2 is the share of between-cohort variation not explained by
    sampling error (0 % = homogeneous, > 50 % = substantial heterogeneity).
    """
    effects = np.asarray(effects, dtype=float)
    variances = np.asarray(variances, dtype=float)
    k = len(effects)
    weights = 1 / variances
    fixed = np.sum(weights * effects) / np.sum(weights)
    q = float(np.sum(weights * (effects - fixed) ** 2))
    c = np.sum(weights) - np.sum(weights ** 2) / np.sum(weights)
    tau2 = max(0.0, (q - (k - 1)) / c) if k > 1 else 0.0
    random_weights = 1 / (variances + tau2)
    pooled = float(np.sum(random_weights * effects) / np.sum(random_weights))
    se = float(np.sqrt(1 / np.sum(random_weights)))
    z = pooled / se
    return MetaResult(
        pooled=pooled, std_err=se, ci_low=pooled - 1.959964 * se, ci_high=pooled + 1.959964 * se,
        z=float(z), p_value=float(2 * stats.norm.sf(abs(z))),
        q_statistic=q, q_p_value=float(stats.chi2.sf(q, k - 1)) if k > 1 else float("nan"),
        i_squared=float(max(0.0, (q - (k - 1)) / q)) if q > 0 else 0.0,
        tau_squared=float(tau2), n_studies=k,
    )


def hedges_g_variance(g: float, n_case: int, n_control: int) -> float:
    """Sampling variance of Hedges' g (large-sample approximation)."""
    return (n_case + n_control) / (n_case * n_control) + g ** 2 / (2 * (n_case + n_control))


def interaction_lrt(
    scores: pd.DataFrame, labels: pd.Series, cohort: pd.Series, components: list[str]
) -> dict[str, float]:
    """LRT of cohort x component interaction in a pooled logistic regression.

    Null model:        case ~ cohort + components
    Alternative model: case ~ cohort + components + components:cohort
    A small p-value means the association of the components with sarcopenia
    differs between cohorts. Scores should be standardised within each cohort
    so that differences in projected-score scale are not mistaken for
    different associations.
    """
    y = (labels == CASE).astype(float).values
    dummies = pd.get_dummies(cohort, drop_first=True, dtype=float)
    dummies.index = scores.index
    base = pd.concat([dummies, scores[components]], axis=1)
    interactions = pd.concat(
        {f"{pc}:{level}": scores[pc] * dummies[level] for pc in components for level in dummies.columns},
        axis=1,
    )
    full = pd.concat([base, interactions], axis=1)
    null_fit = sm.Logit(y, sm.add_constant(base.values, has_constant="add")).fit(disp=0, maxiter=200)
    full_fit = sm.Logit(y, sm.add_constant(full.values, has_constant="add")).fit(disp=0, maxiter=200)
    statistic = float(2 * (full_fit.llf - null_fit.llf))
    df = interactions.shape[1]
    return {"lr_statistic": statistic, "df": df, "p_value": float(stats.chi2.sf(statistic, df)),
            "n": int(len(y)), "n_case": int(y.sum())}


def selection_stability(
    scores: pd.DataFrame,
    labels: pd.Series,
    n_subsamples: int = 50,
    fraction: float = 0.8,
    lasso_repeats: int = 10,
    seed: int = 0,
) -> pd.DataFrame:
    """Selection probability of each component under random subsampling.

    Each subsample keeps `fraction` of the cases and of the controls (without
    replacement) and runs the same repeated-LASSO selection rule. Returns one
    row per component with the selection probability and a Wilson 95 % CI.
    """
    rng = np.random.default_rng(seed)
    case_index = np.where(labels.values == CASE)[0]
    control_index = np.where(labels.values != CASE)[0]
    counts = pd.Series(0, index=scores.columns)
    for _ in range(n_subsamples):
        chosen = np.concatenate([
            rng.choice(case_index, int(round(fraction * len(case_index))), replace=False),
            rng.choice(control_index, int(round(fraction * len(control_index))), replace=False),
        ])
        result = lasso_logistic_selection(scores.iloc[chosen], labels.iloc[chosen], n_repeats=lasso_repeats,
                                          seed=int(rng.integers(0, 1_000_000)))
        counts[result.selected_pcs] += 1
    probability = counts / n_subsamples
    z = 1.959964
    denominator = 1 + z ** 2 / n_subsamples
    centre = (probability + z ** 2 / (2 * n_subsamples)) / denominator
    half = z * np.sqrt(probability * (1 - probability) / n_subsamples + z ** 2 / (4 * n_subsamples ** 2)) / denominator
    return pd.DataFrame({"selection_probability": probability, "ci_low": centre - half, "ci_high": centre + half,
                         "n_subsamples": n_subsamples})
