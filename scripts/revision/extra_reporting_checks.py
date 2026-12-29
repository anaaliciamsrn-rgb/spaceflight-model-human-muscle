"""Reporting checks added after the plan (DEVIATIONS.md item 6). No new model is fitted.

1. Correlation of the three component scores in GSE111016 and their univariate tests (collinearity).
2. Rank of the original model under other ways of combining the 31 cohort AUCs (aggregation).
3. Number of people behind the 1,282 samples of the 31 evaluation cohorts (paired cohorts count once per person).
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results"
out = R / "revision" / "extra_reporting"
out.mkdir(parents=True, exist_ok=True)

s = pd.read_csv(R / "replication/projected_scores.csv")
s = s[s.dataset_id == "GSE111016"]
corr = s[["PC3", "PC4", "PC6"]].corr()
corr.to_csv(out / "singapore_score_correlations.csv")
ct = pd.read_csv(R / "replication/component_tests.csv")
ct = ct[ct.dataset_id == "GSE111016"].set_index("component").loc[["PC3", "PC4", "PC6"]]
ct[["mean_case", "mean_control", "welch_p", "mannwhitney_p", "hedges_g"]].to_csv(out / "singapore_univariate.csv")
glm = pd.read_csv(R / "replication/discovery_glm.csv").set_index("component")

auc = pd.read_csv(R / "preregistered/translator_arena/auc_matrix.csv", index_col=0)
t1 = pd.read_csv(R / "transfer_panel/table1_datasets.csv").set_index("dataset_id")
cat = t1.category.reindex(auc.columns)
n = (t1.n_case + t1.n_control).reindex(auc.columns)
T0 = "T0 paper: OSD-103 PC3+PC4+PC6"
T6 = "T6 human-only: GSE111016 PCs"
agg = {
    "overall score (mean of category medians)": auc.T.groupby(cat).median().mean(),
    "mean of 31 AUCs": auc.mean(axis=1),
    "median of 31 AUCs": auc.median(axis=1),
    "sample-size weighted mean": (auc * n).sum(axis=1) / n.sum(),
    "mean of category means": auc.T.groupby(cat).mean().mean(),
}
rows = []
for name, v in agg.items():
    rows.append({"aggregation": name, "T0": v[T0], "T0_rank_of_47": int((v > v[T0]).sum() + 1),
                 "T6": v[T6], "T0_minus_T6": v[T0] - v[T6]})
agg_table = pd.DataFrame(rows)
agg_table.to_csv(out / "aggregation_sensitivity.csv", index=False)

total, pairs = 0, 0
for d in auc.columns:
    total += int(n[d])
for d in sorted((R.parent / "data/raw/transfer_panel").iterdir()):
    if (d / "meta.json").exists() and json.loads((d / "meta.json").read_text(encoding="utf-8")).get("paired"):
        pairs += pd.read_csv(d / "samples.csv")["pair_id"].nunique()
people = pd.DataFrame([{"samples_31_cohorts": total, "paired_people": pairs, "people": total - pairs}])
people.to_csv(out / "people_count.csv", index=False)

pd.set_option("display.width", 200)
print(corr.round(3))
print(ct[["mean_case", "mean_control", "welch_p", "hedges_g"]].round(3))
print(glm[["coef", "p_value"]].round(4))
print(agg_table.round(3).to_string(index=False))
print(people.to_string(index=False))
