"""Experiment 1 (PLAN.md): dependency-aware uncertainty. 1a, 1b and 1d here; 1c in exp1c_arena_bootstrap.py."""

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from common import (N_BOOT, OUT, ROOT, SEED, auc, ci, cluster_of, frozen_probabilities, load, paired_ids,
                    sample_info, stratified_boot_indices)

out = OUT / "exp1_dependency"
out.mkdir(parents=True, exist_ok=True)
cohorts, category = load()
p = frozen_probabilities(cohorts)
info = sample_info(cohorts)

# ---- 1a / 1b: paired cohorts -------------------------------------------------------------
rows = []
for d in paired_ids():
    frame = info[d].assign(p=p[d])
    y, s = frame["y"].to_numpy(), frame["p"].to_numpy()
    point = auc(y, s)
    rng = np.random.default_rng(SEED)
    sample_boot = [auc(y[i], s[i]) for i in (stratified_boot_indices(y, rng) for _ in range(N_BOOT))]
    pairs = frame.pivot_table(index="pair_id", columns="y", values="p")  # one case (1) and one control (0)
    diff = (pairs[1] - pairs[0]).to_numpy()
    groups = frame.groupby("pair_id").indices
    ids = np.array(list(groups))
    rng = np.random.default_rng(SEED)
    part_auc, part_conc = [], []
    for _ in range(N_BOOT):
        pick = rng.choice(len(ids), len(ids))
        idx = np.concatenate([groups[ids[k]] for k in pick])
        part_auc.append(auc(y[idx], s[idx]))
        dd = diff[pick]
        part_conc.append(((dd > 0).sum() + 0.5 * (dd == 0).sum()) / len(dd))
    n_pos, n_neg = int((diff > 0).sum()), int((diff < 0).sum())
    rows.append({
        "dataset_id": d, "category": category[d], "n_pairs": len(diff),
        "auc_unpaired": point,
        "ci_sample_low": ci(sample_boot)[0], "ci_sample_high": ci(sample_boot)[1],
        "ci_participant_low": ci(part_auc)[0], "ci_participant_high": ci(part_auc)[1],
        "paired_concordance": ((diff > 0).sum() + 0.5 * (diff == 0).sum()) / len(diff),
        "concordance_ci_low": ci(part_conc)[0], "concordance_ci_high": ci(part_conc)[1],
        "n_up": n_pos, "n_down": n_neg,
        "sign_test_p": stats.binomtest(n_pos, n_pos + n_neg, 0.5).pvalue,
        "wilcoxon_p": stats.wilcoxon(diff).pvalue,
    })
paired = pd.DataFrame(rows)
paired["ci_width_ratio"] = ((paired.ci_participant_high - paired.ci_participant_low)
                            / (paired.ci_sample_high - paired.ci_sample_low))
paired["sample_ci_excludes_05"] = (paired.ci_sample_low > 0.5) | (paired.ci_sample_high < 0.5)
paired["participant_ci_excludes_05"] = (paired.ci_participant_low > 0.5) | (paired.ci_participant_high < 0.5)
paired["concordance_ci_excludes_05"] = (paired.concordance_ci_low > 0.5) | (paired.concordance_ci_high < 0.5)
paired.to_csv(out / "paired_cohorts.csv", index=False)
by_cat = paired.groupby("category")[["auc_unpaired", "paired_concordance"]].median()
by_cat.to_csv(out / "paired_by_category.csv")

# ---- 1d: study clusters --------------------------------------------------------------------
table = pd.DataFrame({"auc": {d: auc(info[d]["y"].to_numpy(), p[d]) for d in p}})
table["category"] = category.reindex(table.index)
table["cluster"] = [cluster_of(d) for d in table.index]
table.to_csv(out / "cohort_auc_with_clusters.csv")


def category_tests(t: pd.DataFrame, label: str) -> list[dict]:
    res = []
    sarc = t.loc[t.category == "sarcopenia", "auc"].to_numpy()
    for other in ("ageing", "disease_related_weakness"):
        a = t.loc[t.category == other, "auc"].to_numpy()
        test = stats.mannwhitneyu(a, sarc, alternative="two-sided", method="exact")
        res.append({"analysis": label, "comparison": f"{other} - sarcopenia",
                    "median_difference": np.median(a) - np.median(sarc), "n_other": len(a),
                    "n_sarcopenia": len(sarc), "p_two_sided": test.pvalue})
    holm = multipletests([r["p_two_sided"] for r in res], method="holm")[1]
    for r, h in zip(res, holm):
        r["p_holm"] = h
    return res


collapsed = table.groupby(["cluster", "category"], as_index=False, observed=True)["auc"].mean()
collapsed["n_cohorts"] = table.groupby(["cluster", "category"], observed=True).size().to_numpy()
collapsed.to_csv(out / "cluster_collapsed_units.csv", index=False)
tests = pd.DataFrame(category_tests(table, "cohorts as units (paper)")
                     + category_tests(collapsed, "study clusters as units"))
tests.to_csv(out / "category_tests_clusters.csv", index=False)

pd.set_option("display.width", 250)
print(paired.round(3).to_string(index=False))
print(by_cat.round(3))
print(collapsed[collapsed.n_cohorts > 1].round(3).to_string(index=False))
print(tests.round(4).to_string(index=False))
