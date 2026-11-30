"""What does the frozen PC3+PC4+PC6 model detect? (Part 3 of the manuscript; exploratory, post hoc.)

The plan was written and hashed before this analysis was run (docs/category_discovery/PLAN.md), but the
category medians of the original model were already known, so nothing here is pre-registered.

A. How much of the variance of the saved 47 x 31 AUC matrix is explained by the evaluation cohort and
   how much by the reference (two-way additive decomposition).
B. Does the model depend on the sarcopenia labels of GSE111016? 1000 label shuffles, refitting the
   original model (T0) and the human-only model (T6). Saves the T0 null and the frozen coefficients.
C. Does the frozen model detect aging and disease-related weakness better than sarcopenia? Difference of
   category medians (stratified bootstrap, 2000 draws) and exact Mann-Whitney test between cohorts.

Inputs:  results/preregistered/translator_arena/ and the raw panel data (data/raw/transfer_panel).
Outputs: results/category_discovery/
Run:     python scripts/exploratory/category_discovery.py   (about 5 min)
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

from transcomp_r.utils.paths import PREREGISTERED_DIR, PROJECT_ROOT, RESULTS_DIR, ensure_dir

sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "preregistered"))
import translator_arena as ta  # noqa: E402

ARENA = PREREGISTERED_DIR / "translator_arena"
OUT = RESULTS_DIR / "category_discovery"
SEED, N_PERM, N_BOOT = 2026, 1000, 2000
T0, T6 = "T0 paper: OSD-103 PC3+PC4+PC6", "T6 human-only: GSE111016 PCs"


def decompose(matrix: pd.DataFrame) -> dict[str, float]:
    """Share of the total sum of squares explained by cohorts (columns), references (rows) and the rest."""
    v = matrix.values
    grand = v.mean()
    total = ((v - grand) ** 2).sum()
    reference = v.shape[1] * ((v.mean(1) - grand) ** 2).sum()
    cohort = v.shape[0] * ((v.mean(0) - grand) ** 2).sum()
    return {"n_ref": v.shape[0], "n_cohort": v.shape[1], "cohort_pct": 100 * cohort / total,
            "reference_pct": 100 * reference / total, "residual_pct": 100 * (total - reference - cohort) / total}


def fit(x: np.ndarray, labels: np.ndarray) -> LogisticRegression:
    """Same nearly unpenalised logistic model as transcomp_r.analysis.statistics.transfer_scores."""
    return LogisticRegression(C=1e6, max_iter=10_000).fit(x, labels)


def main() -> None:
    """Run A, B and C and write the tables."""
    ensure_dir(OUT)
    auc = pd.read_csv(ARENA / "auc_matrix.csv", index_col=0)
    group = pd.read_csv(ARENA / "summary.csv").set_index("translator")["group"].reindex(auc.index)
    evaluation = list(auc.columns)

    # ------------------------------------------------------------------ A
    a = pd.DataFrame({"all 47": decompose(auc),
                      "muscle (T0,T1,T2,T4)": decompose(auc[group.isin(["T0", "T1", "T2", "T4"])])}).T
    a.to_csv(OUT / "A_variance.csv")
    print("A\n", a.round(1).to_string(), flush=True)

    # ------------------------------------------------------------------ data
    cohorts, category = ta.load_cohorts()
    category = category.reindex(evaluation)
    train_x, train_y = cohorts[ta.TRAIN_ID]
    y_train = (train_y == "SA").astype(int).values
    y = {d: (cohorts[d][1] == "SA").astype(int).values for d in evaluation}
    pca = PCA(n_components=7, random_state=0).fit(train_x.values)
    axes = {"T0": ta.load_published_mouse_loadings()[["PC3", "PC4", "PC6"]],
            "T6": pd.DataFrame(pca.components_.T, index=train_x.columns, columns=[f"H{i + 1}" for i in range(7)])}

    def prepare(ax: pd.DataFrame) -> tuple[np.ndarray, dict[str, np.ndarray], np.ndarray, np.ndarray]:
        """Scores of the training cohort and of every evaluation cohort, scaled with the training cohort only."""
        train = ta.project(train_x, ax)
        mean, sd = train.mean().values, train.std(ddof=0).values
        test = {d: (ta.project(cohorts[d][0], ax).values - mean) / sd for d in evaluation}
        return (train.values - mean) / sd, test, mean, sd

    def aucs_from(weights: np.ndarray, test: dict[str, np.ndarray]) -> pd.Series:
        return pd.Series({d: roc_auc_score(y[d], test[d] @ weights) for d in evaluation})

    prep = {k: prepare(ax) for k, ax in axes.items()}
    models = {k: fit(p[0], y_train) for k, p in prep.items()}
    real = {k: aucs_from(models[k].coef_[0], prep[k][1]) for k in prep}
    for key, name in (("T0", T0), ("T6", T6)):  # must reproduce the saved arena exactly
        assert (real[key] - auc.loc[name]).abs().max() < 1e-6
    pd.DataFrame({"term": ["intercept", "PC3", "PC4", "PC6"],
                  "coef_standardized": [models["T0"].intercept_[0], *models["T0"].coef_[0]],
                  "train_mean": [np.nan, *prep["T0"][2]],
                  "train_sd": [np.nan, *prep["T0"][3]]}).to_csv(OUT / "frozen_coefficients.csv", index=False)

    # ------------------------------------------------------------------ B
    rng = np.random.default_rng(SEED)
    shuffles = [rng.permutation(y_train) for _ in range(N_PERM)]
    rows = []
    for key, (x, test, _, _) in prep.items():
        real_overall, real_category = ta.overall(real[key], category)
        null = [ta.overall(aucs_from(fit(x, s).coef_[0], test), category) for s in shuffles]
        overall, by_category = np.array([n[0] for n in null]), pd.DataFrame([n[1] for n in null])
        if key == "T0":
            pd.DataFrame({"overall": overall}).to_csv(OUT / "B_null_overall_T0.csv", index=False)
        for what, value, values in [("overall", real_overall, overall),
                                    *[(c, real_category[c], by_category[c]) for c in real_category.index]]:
            rows.append({"model": key, "what": what, "real": value, "null_mean": values.mean(),
                         "null_95": np.percentile(values, 95),
                         "p": (1 + (values >= value).sum()) / (1 + N_PERM)})
    b = pd.DataFrame(rows)
    b["p_holm"] = np.nan
    for key in prep:  # Holm over the eight categories
        p = b.loc[(b.model == key) & (b.what != "overall"), "p"].sort_values()
        b.loc[p.index, "p_holm"] = np.minimum(1, np.maximum.accumulate(p.values * np.arange(len(p), 0, -1)))
    b.to_csv(OUT / "B_label_permutation.csv", index=False)
    print("B\n", b.round(3).to_string(), flush=True)

    # ------------------------------------------------------------------ C
    score = {d: prep["T0"][1][d] @ models["T0"].coef_[0] for d in evaluation}

    def median(values: dict[str, float], cat: str, drop: tuple[str, ...] = ()) -> float:
        return np.median([values[d] for d in evaluation if category[d] == cat and d not in drop])

    out = []
    for cat in ("ageing", "disease_related_weakness"):
        for drop in ((), ("GSE174106",)):
            boot_rng, boots = np.random.default_rng(SEED), []
            needed = [d for d in evaluation if category[d] in (cat, "sarcopenia")]
            for _ in range(N_BOOT):
                drawn = {}
                for d in needed:
                    case, control = np.where(y[d] == 1)[0], np.where(y[d] == 0)[0]
                    ix = np.r_[boot_rng.choice(case, len(case)), boot_rng.choice(control, len(control))]
                    drawn[d] = roc_auc_score(y[d][ix], score[d][ix])
                boots.append(median(drawn, cat) - median(drawn, "sarcopenia", drop))
            x = [real["T0"][d] for d in evaluation if category[d] == cat]
            s = [real["T0"][d] for d in evaluation if category[d] == "sarcopenia" and d not in drop]
            out.append({"contrast": f"{cat} - sarcopenia", "dropped": ",".join(drop),
                        "diff": np.median(x) - np.median(s), "lo": np.percentile(boots, 2.5),
                        "hi": np.percentile(boots, 97.5), "n1": len(x), "n2": len(s),
                        "mw_p_two_sided": stats.mannwhitneyu(x, s, method="exact").pvalue})
    c = pd.DataFrame(out)
    c.to_csv(OUT / "C_aging_vs_sarcopenia.csv", index=False)
    print("C\n", c.round(3).to_string(), flush=True)


if __name__ == "__main__":
    main()
