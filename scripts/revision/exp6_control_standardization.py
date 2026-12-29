"""Experiment 6 (added on 4 Dec 2026): control-only standardization.

Retrospective sensitivity analysis, not a new validation: it uses the control labels of each
test cohort to standardize that cohort, so it is not label-free like the main analysis.

In the main analysis every gene is z-scored over all samples of a cohort: z = (x - m) / s.
Here every gene is instead standardized with the mean and SD of the controls of the comparison:
z' = (x - m_c) / s_c. Because both are per-gene affine maps of the same values,
z' = (z - mean_controls(z)) / sd_controls(z) exactly, so z' is computed from the cached z.

Two variants:
  A  every cohort, including the training cohort (Singapore), standardized with its controls;
     the frozen model is therefore refitted once in Singapore and then frozen.
  B  only the evaluation cohorts change; the training cohort and the frozen model are unchanged.

Note: a per-gene shift moves every sample of a cohort by the same amount on each component,
so it cannot change an AUC computed within one cohort. Within-cohort AUCs can change only
through the per-gene SD; the pooled AUC (cases and controls from different cohorts) can also
change through the shift.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from common import GENERALIZATION, N_BOOT, OUT, PCS, TRAIN, auc, load
import translator_arena as arena
from transcomp_r.analysis.statistics import bootstrap_auc_ci, transfer_scores
from transcomp_r.analysis.transcomp import load_published_mouse_loadings

RESULTS = OUT / "exp6_control_standardization"
CATEGORIES = ["disease_related_weakness", "ageing", "exercise_training", "frailty", "disuse_unloading",
              "disuse_immobilization", "sarcopenia", "disuse_bed_rest"]


def control_standardize(expression: pd.DataFrame, labels: pd.Series) -> pd.DataFrame:
    controls = expression.loc[labels == "C"]
    sd = controls.std(axis=0, ddof=1)
    keep = sd > 0
    return expression.loc[:, keep].sub(controls.mean(axis=0)[keep], axis=1).div(sd[keep], axis=1)


def probabilities(cohorts: dict, axes: pd.DataFrame) -> dict[str, np.ndarray]:
    train_expression, train_labels = cohorts[TRAIN]
    train_scores = arena.project(train_expression, axes)
    return {d: transfer_scores(train_scores, train_labels, arena.project(e, axes), PCS)
            for d, (e, _) in cohorts.items() if d != TRAIN}


def summarize(name: str, cohorts: dict, prob: dict, category: pd.Series) -> tuple[dict, pd.DataFrame]:
    rows = []
    for d, p in prob.items():
        y = (cohorts[d][1] == "SA").astype(int).values
        rows.append({"variant": name, "dataset_id": d, "category": category.get(d, "sarcopenia"),
                     "n_case": int(y.sum()), "n_control": int((1 - y).sum()), "auc": auc(y, p)})
    per = pd.DataFrame(rows)
    per.loc[per.dataset_id.isin(GENERALIZATION), "category"] = "sarcopenia"

    # Generalization: pooled AUC (all case-control pairs) and within-cohort pairs AUC.
    ys = [(cohorts[d][1] == "SA").astype(int).values for d in GENERALIZATION]
    ps = [prob[d] for d in GENERALIZATION]
    y_all, p_all = np.concatenate(ys), np.concatenate(ps)
    # Same bootstrap as the main analysis (bootstrap_auc_ci, 2,000 resamples, seed 2026).
    pooled, lo, hi = bootstrap_auc_ci(y_all, p_all, n_resamples=N_BOOT, seed=2026)
    sub = per[per.dataset_id.isin(GENERALIZATION)]
    w = sub.n_case * sub.n_control
    within = float((sub.auc * w).sum() / w.sum())

    med = per.groupby("category").auc.median().reindex(CATEGORIES)
    overall = float(med.mean())
    out = {"variant": name, "pooled_auc": pooled, "pooled_lo": lo, "pooled_hi": hi,
           "within_pairs_auc": within, "overall_score": overall}
    for c in CATEGORIES:
        out[f"median_{c}"] = float(med[c])
    sarc = per[per.category == "sarcopenia"].auc
    for c, key in (("ageing", "aging"), ("disease_related_weakness", "disease")):
        other = per[per.category == c].auc
        out[f"diff_{key}"] = float(other.median() - sarc.median())
        out[f"p_{key}"] = float(stats.mannwhitneyu(other, sarc, alternative="two-sided", method="exact").pvalue)
    for d, y, pr in zip(GENERALIZATION, ys, ps):
        a, l, h = bootstrap_auc_ci(y, pr, n_resamples=N_BOOT, seed=2026)
        out[f"auc_{d}"], out[f"lo_{d}"], out[f"hi_{d}"] = a, l, h
    return out, per


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    cohorts, category = load()
    axes = load_published_mouse_loadings()[PCS]

    restd = {d: (control_standardize(e, y), y) for d, (e, y) in cohorts.items()}
    variant_b = {d: (cohorts[d] if d == TRAIN else restd[d]) for d in cohorts}

    summaries, tables = [], []
    for name, data in (("main (all samples)", cohorts), ("A: controls, all cohorts", restd),
                       ("B: controls, evaluation cohorts only", variant_b)):
        s, per = summarize(name, data, probabilities(data, axes), category)
        summaries.append(s)
        tables.append(per)
    summary = pd.DataFrame(summaries)
    pd.concat(tables).to_csv(RESULTS / "per_cohort_auc.csv", index=False)
    summary.to_csv(RESULTS / "summary.csv", index=False)

    # Holm over the two category comparisons, as in the main analysis.
    for i, row in summary.iterrows():
        p = sorted([(row.p_aging, "aging"), (row.p_disease, "disease")])
        holm = {p[0][1]: min(1, 2 * p[0][0])}
        holm[p[1][1]] = min(1, max(holm[p[0][1]], p[1][0]))
        summary.loc[i, "p_aging_holm"], summary.loc[i, "p_disease_holm"] = holm["aging"], holm["disease"]
    summary.to_csv(RESULTS / "summary.csv", index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 40):
        print(summary.T.to_string())


if __name__ == "__main__":
    main()
