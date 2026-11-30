"""Component selection (repeated LASSO) and significance testing (logistic GLM).

These two steps reproduce the "Cross Validation" and "Linear Regression
Modeling" blocks of the authors' R code:

    1. L1-penalised logistic regression (glmnet, family = "binomial",
       alpha = 1) repeated `n_repeats` times with k-fold CV to choose the
       penalty; a component is selected when its coefficient is non-zero in
       at least half of the repeats (authors' code: non_zero_count > 9 of 20).
    2. Unpenalised logistic GLM on the selected components; Wald p-values
       equal those of R's summary(glm(..., family = binomial)).

Caveat (selective inference): when steps 1 and 2 use the same samples, the
GLM p-values are optimistic. Nested cross-validation (analysis/nested_cv.py)
quantifies this optimism.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
import pandas as pd
import statsmodels.api as sm
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

from transcomp_r.data.human import CASE

# scikit-learn >= 1.8 warns that penalty="l1" with liblinear is moving to the
# l1_ratio API. The numerical behaviour is unchanged; the warning would be
# printed for each of the ~3,000 fits per selection run, so it is silenced.
warnings.filterwarnings("ignore", category=FutureWarning, module="sklearn")
warnings.filterwarnings("ignore", category=UserWarning, module="sklearn")
warnings.filterwarnings("ignore", category=ConvergenceWarning)

DEFAULT_C_GRID = np.logspace(-3, 2, 30)


@dataclass(frozen=True)
class LassoSelectionResult:
    """Outcome of repeated L1-logistic selection: how often each component is kept, and the selected set."""
    frequency: pd.Series      # repeats (out of n_repeats) with a non-zero coefficient
    selected_pcs: list[str]   # components with frequency >= selection_fraction * n_repeats
    n_repeats: int


def lasso_logistic_selection(
    scores: pd.DataFrame,
    labels: pd.Series,
    n_repeats: int = 20,
    n_folds: int = 5,
    seed: int = 12345,
    c_grid: np.ndarray = DEFAULT_C_GRID,
    selection_fraction: float = 0.5,
) -> LassoSelectionResult:
    """Repeated L1-logistic selection of components.

    glmnet standardises predictors internally (standardize = TRUE is never
    switched off in the authors' code), so component scores are standardised
    here as well before fitting.
    """
    y = (labels == CASE).astype(int).values
    x = StandardScaler().fit_transform(scores.values)
    components = list(scores.columns)
    nonzero = pd.Series(0, index=components)
    rng = np.random.default_rng(seed)

    for _ in range(n_repeats):
        folds = StratifiedKFold(n_splits=n_folds, shuffle=True,
                                random_state=int(rng.integers(0, 1_000_000)))
        best_c, best_accuracy = None, -np.inf
        for c in c_grid:
            accuracies = []
            for train, test in folds.split(x, y):
                model = LogisticRegression(penalty="l1", solver="liblinear", C=c, max_iter=10_000)
                model.fit(x[train], y[train])
                accuracies.append(model.score(x[test], y[test]))
            if np.mean(accuracies) > best_accuracy:
                best_accuracy, best_c = float(np.mean(accuracies)), c
        final = LogisticRegression(penalty="l1", solver="liblinear", C=best_c, max_iter=10_000)
        final.fit(x, y)
        nonzero += (np.abs(final.coef_.ravel()) > 1e-8).astype(int)

    # ">=" mirrors the authors' R code (`non_zero_count > 9` for 20 repeats).
    selected = [pc for pc in components if nonzero[pc] >= n_repeats * selection_fraction]
    return LassoSelectionResult(frequency=nonzero, selected_pcs=selected, n_repeats=n_repeats)


def glm_significance(
    scores: pd.DataFrame,
    labels: pd.Series,
    components: list[str],
    covariates: pd.DataFrame | None = None,
    alpha: float = 0.05,
) -> pd.DataFrame:
    """Logistic GLM of case status on `components` (plus optional covariates).

    Returns one row per component with the coefficient, standard error, Wald
    z, p-value, odds ratio per unit of score and its 95 % confidence interval,
    and the number of cases and controls. Covariate rows are not reported.
    """
    columns = ["coef", "std_err", "z", "p_value", "odds_ratio", "or_ci_low", "or_ci_high",
               "significant", "n_case", "n_control"]
    if not components:
        return pd.DataFrame(columns=columns)

    y = (labels == CASE).astype(int)
    design = scores[components].copy()
    if covariates is not None:
        design = design.join(covariates.loc[design.index])
    design = sm.add_constant(design.astype(float), has_constant="add")
    fit = sm.Logit(y.values, design.values).fit(disp=0)
    params = pd.Series(fit.params, index=design.columns)
    errors = pd.Series(fit.bse, index=design.columns)
    pvalues = pd.Series(fit.pvalues, index=design.columns)
    zvalues = pd.Series(fit.tvalues, index=design.columns)

    result = pd.DataFrame({
        "coef": params[components],
        "std_err": errors[components],
        "z": zvalues[components],
        "p_value": pvalues[components],
    })
    result["odds_ratio"] = np.exp(result["coef"])
    result["or_ci_low"] = np.exp(result["coef"] - 1.959964 * result["std_err"])
    result["or_ci_high"] = np.exp(result["coef"] + 1.959964 * result["std_err"])
    result["significant"] = result["p_value"] < alpha
    result["n_case"] = int(y.sum())
    result["n_control"] = int((1 - y).sum())
    result.index.name = "component"
    return result[columns]
