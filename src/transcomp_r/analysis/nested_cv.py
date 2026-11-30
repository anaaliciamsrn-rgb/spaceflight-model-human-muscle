"""Nested cross-validation: an out-of-sample estimate free of double dipping.

The problem: in the original design the LASSO chooses components on the same
human samples on which the GLM then measures significance (selective
inference), so in-sample performance is optimistic.

The solution: two levels of cross-validation.
    outer loop  holds out test samples that take part in nothing else
    inner loop  runs the repeated-LASSO selection on the outer training fold
                only, exactly as the original method does
    the logistic model fitted on the outer training fold with the selected
    components is scored by AUC on the held-out samples

The gap between the naive (same-data) AUC and the nested AUC measures how
much the selection-then-test design inflates apparent performance.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

from transcomp_r.analysis.selection import lasso_logistic_selection
from transcomp_r.data.human import CASE


@dataclass(frozen=True)
class NestedCVResult:
    """Out-of-sample AUC with selection inside each training fold, next to the optimistic same-data AUC."""
    auc_nested: float                       # mean out-of-sample AUC
    auc_per_fold: list[float]
    auc_naive: float                        # selection and evaluation on the same data
    optimism: float                         # auc_naive - auc_nested
    selected_per_fold: list[list[str]]
    selection_stability: dict[str, float]   # fraction of outer folds selecting each component


def nested_cv_auc(
    scores: pd.DataFrame,
    labels: pd.Series,
    n_outer_folds: int = 5,
    n_repeats: int = 4,
    lasso_repeats: int = 10,
    seed: int = 0,
) -> NestedCVResult:
    """Nested CV over projected component scores.

    `lasso_repeats` is smaller than the 20 repeats of the original method only
    because selection runs once per outer fold (5 x 4 = 20 times); the
    selection rule (non-zero in at least half of the repeats) is unchanged.
    If the LASSO selects nothing in a fold, all components are used.
    """
    y = (labels == CASE).astype(int).values
    x = scores.values
    components = list(scores.columns)
    rng = np.random.default_rng(seed)
    fold_aucs: list[float] = []
    selected_per_fold: list[list[str]] = []

    for _ in range(n_repeats):
        outer = StratifiedKFold(n_splits=n_outer_folds, shuffle=True,
                                random_state=int(rng.integers(0, 1_000_000)))
        for train, test in outer.split(x, y):
            selection = lasso_logistic_selection(
                scores.iloc[train], labels.iloc[train],
                n_repeats=lasso_repeats, seed=int(rng.integers(0, 1_000_000)),
            )
            chosen = selection.selected_pcs or components
            selected_per_fold.append(selection.selected_pcs)
            columns = [components.index(pc) for pc in chosen]
            scaler = StandardScaler().fit(x[train][:, columns])
            model = LogisticRegression(max_iter=10_000)
            model.fit(scaler.transform(x[train][:, columns]), y[train])
            if len(np.unique(y[test])) < 2:
                continue
            probability = model.predict_proba(scaler.transform(x[test][:, columns]))[:, 1]
            fold_aucs.append(roc_auc_score(y[test], probability))

    # Naive baseline: select and evaluate on the same samples.
    selection_all = lasso_logistic_selection(scores, labels, n_repeats=lasso_repeats, seed=seed)
    chosen_all = selection_all.selected_pcs or components
    columns_all = [components.index(pc) for pc in chosen_all]
    scaler_all = StandardScaler().fit(x[:, columns_all])
    model_all = LogisticRegression(max_iter=10_000).fit(scaler_all.transform(x[:, columns_all]), y)
    auc_naive = roc_auc_score(y, model_all.predict_proba(scaler_all.transform(x[:, columns_all]))[:, 1])

    stability = {
        pc: sum(pc in chosen for chosen in selected_per_fold) / len(selected_per_fold)
        for pc in components
    }
    auc_nested = float(np.mean(fold_aucs)) if fold_aucs else float("nan")
    return NestedCVResult(
        auc_nested=auc_nested,
        auc_per_fold=fold_aucs,
        auc_naive=float(auc_naive),
        optimism=float(auc_naive - auc_nested),
        selected_per_fold=selected_per_fold,
        selection_stability=stability,
    )
