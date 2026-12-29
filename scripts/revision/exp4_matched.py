"""Experiment 4 (PLAN.md): the arena with exactly three components per trainable reference.

Rule B (primary): the paper's repeated-LASSO selection on GSE111016 only, forced to three components.
Rule A (secondary): the first three components by explained variance.
Also checks that the rebuilt original references reproduce results/preregistered/translator_arena/auc_matrix.csv.
"""

import pickle

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

from common import CACHE, OUT, ROOT, TRAIN, arena, load
from transcomp_r.analysis.selection import glm_significance, lasso_logistic_selection
from transcomp_r.utils.config import load_analysis_config

out = OUT / "exp4_matched"
out.mkdir(parents=True, exist_ok=True)
cohorts, category = load()
evaluation = [c for c in cohorts if c != TRAIN]
category = category.reindex(evaluation)
saved_auc = pd.read_csv(ROOT / "results/preregistered/translator_arena/auc_matrix.csv", index_col=0)
saved_summary = pd.read_csv(ROOT / "results/preregistered/translator_arena/summary.csv")

path = CACHE / "translators.pkl"
if path.exists():
    translators = pickle.loads(path.read_bytes())
else:
    translators = arena.build_translators()
    train_expression, _ = cohorts[TRAIN]
    pca = PCA(n_components=7, random_state=0).fit(train_expression.values)
    translators["T6 human-only: GSE111016 PCs"] = {
        "group": "T6", "axes": pd.DataFrame(pca.components_.T, index=train_expression.columns,
                                            columns=[f"H{i + 1}" for i in range(7)])}
    path.write_bytes(pickle.dumps(translators))

lasso = load_analysis_config()["lasso_selection"]
train_expression, train_labels = cohorts[TRAIN]


def rule_b(axes: pd.DataFrame) -> tuple[list[str], pd.DataFrame]:
    scores = arena.project(train_expression, axes)
    sel = lasso_logistic_selection(scores, train_labels, n_repeats=lasso["n_repeats"], n_folds=lasso["n_folds"],
                                   seed=lasso["seed"], c_grid=np.logspace(*lasso["c_grid_log10"]),
                                   selection_fraction=lasso["selection_fraction"])
    freq = sel.frequency.reindex(axes.columns).fillna(0)
    third = sorted(freq.values, reverse=True)[2]
    pool = [c for c in axes.columns if freq[c] >= third]
    try:
        pvals = glm_significance(scores, train_labels, pool)["p_value"].reindex(axes.columns)
    except Exception:  # noqa: BLE001 - separation: fall back to frequency and index only
        pvals = pd.Series(np.nan, index=axes.columns)
    order = sorted(axes.columns, key=lambda c: (-freq[c], pvals[c] if np.isfinite(pvals[c]) else 9.0,
                                                list(axes.columns).index(c)))
    detail = pd.DataFrame({"lasso_frequency": freq, "glm_p_in_pool": pvals})
    return order[:3], detail


rows, repro, details, probs = [], [], [], {}
for name, spec in translators.items():
    axes = spec["axes"]
    original = arena.trained_aucs(axes, cohorts, evaluation)
    if name in saved_auc.index:
        repro.append({"translator": name, "max_abs_diff_vs_saved": float(np.max(np.abs(
            pd.Series(original)[evaluation].to_numpy() - saved_auc.loc[name, evaluation].to_numpy())))})
    k = axes.shape[1]
    if spec["group"] == "T0":
        variants = {"original (3)": list(axes.columns)}
    else:
        chosen_b, detail = rule_b(axes) if k > 3 else (list(axes.columns), None)
        variants = {"Rule B (LASSO top 3)": chosen_b, "Rule A (first 3)": list(axes.columns[:3])}
        if detail is not None:
            details.append(detail.assign(translator=name))
    for rule, cols in variants.items():
        aucs = pd.Series(arena.trained_aucs(axes[cols], cohorts, evaluation))
        score, by_cat = arena.overall(aucs, category)
        rows.append({"translator": name, "group": spec["group"], "rule": rule, "n_candidates": k,
                     "components": "+".join(cols), "overall": score,
                     **{f"median_{c}": v for c, v in by_cat.items()}})
        probs[(name, rule)] = cols
    print(f"{name}: k={k}, B={variants.get('Rule B (LASSO top 3)', variants.get('original (3)'))}")

matched = pd.DataFrame(rows)
matched.to_csv(out / "matched_summary_long.csv", index=False)
pd.concat(details).to_csv(out / "rule_b_selection_detail.csv")
pd.DataFrame(repro).to_csv(out / "reproduction_check_references.csv", index=False)
(CACHE / "matched_components.pkl").write_bytes(pickle.dumps(probs))

# Comparisons
orig = saved_summary.set_index("translator")[["group", "overall"]].rename(columns={"overall": "overall_original"})
t0 = matched.query("group == 'T0'")["overall"].iloc[0]
report = []
for rule in ("Rule B (LASSO top 3)", "Rule A (first 3)"):
    m = matched[(matched.rule == rule) | (matched.group == "T0")].set_index("translator")
    trained = m["overall"].sort_values(ascending=False)
    t6 = m.loc["T6 human-only: GSE111016 PCs", "overall"]
    report.append({"rule": rule, "n_trained_references": len(trained),
                   "T0_overall": t0, "T0_rank_among_trained": int((trained > t0).sum() + 1),
                   "best_reference": trained.index[0], "best_overall": trained.iloc[0],
                   "T6_3comp_overall": t6, "T0_minus_T6_3comp": t0 - t6,
                   "T1_3comp_components": m.loc["T1 OSD-103 all 7 PCs", "components"],
                   "median_T2": m[m.group == "T2"]["overall"].median(), "median_T3": m[m.group == "T3"]["overall"].median(),
                   "median_T4": m[m.group == "T4"]["overall"].median()})
report = pd.DataFrame(report)
# Original (mixed-dimension) values for the same quantities.
trained_orig = orig[orig.group.isin(["T0", "T1", "T2", "T3", "T4", "T6"])]["overall_original"].sort_values(ascending=False)
report = pd.concat([pd.DataFrame([{
    "rule": "original arena (mixed dimension)", "n_trained_references": len(trained_orig), "T0_overall": t0,
    "T0_rank_among_trained": int((trained_orig > t0).sum() + 1), "best_reference": trained_orig.index[0],
    "best_overall": trained_orig.iloc[0], "T6_3comp_overall": np.nan,
    "T0_minus_T6_3comp": t0 - orig.loc["T6 human-only: GSE111016 PCs", "overall_original"],
    "median_T2": orig[orig.group == "T2"]["overall_original"].median(),
    "median_T3": orig[orig.group == "T3"]["overall_original"].median(),
    "median_T4": orig[orig.group == "T4"]["overall_original"].median()}]), report])
report.to_csv(out / "matched_report.csv", index=False)
wide = matched.pivot_table(index="translator", columns="rule", values="overall").join(orig)
wide.to_csv(out / "matched_summary_wide.csv")
pd.set_option("display.width", 250)
print(pd.DataFrame(repro)["max_abs_diff_vs_saved"].max(), "max reproduction diff")
print(report.round(3).T.to_string())
print(wide.sort_values("Rule B (LASSO top 3)", ascending=False).round(3).to_string())
