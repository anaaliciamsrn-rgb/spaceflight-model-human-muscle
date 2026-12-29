"""Experiment 5 (PLAN.md): age metadata inventory and covariate-adjusted AUC where eligible."""

import numpy as np
import pandas as pd

from common import N_BOOT, OUT, SEED, auc, ci, frozen_probabilities, load, logit, paired_ids, sample_info, stratified_boot_indices
from transcomp_r.analysis.statistics import hedges_g

out = OUT / "exp5_age"
out.mkdir(parents=True, exist_ok=True)
cohorts, category = load()
info = sample_info(cohorts)
p = frozen_probabilities(cohorts)
paired = set(paired_ids())


def adjusted_auc(y, lp, age):
    """Janes & Pepe covariate-adjusted AUC: residuals of lp on age, regression fitted in controls only."""
    c = y == 0
    slope, intercept = np.polyfit(age[c], lp[c], 1)
    return auc(y, lp - (intercept + slope * age))


inventory, adjusted = [], []
for d in p:
    f = info[d]
    y = f["y"].to_numpy()
    known = f["age"].notna().to_numpy()
    cat = category.get(d, "sarcopenia")
    reason = []
    if d in paired:
        reason.append("paired design (age constant within person)")
    if cat == "ageing":
        reason.append("age defines the outcome")
    if known.mean() < 0.90:
        reason.append(f"age known for {known.mean():.0%} of samples")
    eligible = not reason and min(y.sum(), (1 - y).sum()) >= 4
    row = {"dataset_id": d, "category": cat, "paired": d in paired, "age_known_pct": 100 * known.mean(),
           "age_case_mean": f.loc[f.y == 1, "age"].mean(), "age_control_mean": f.loc[f.y == 0, "age"].mean(),
           "eligible": eligible, "reason_not_eligible": "; ".join(reason)}
    inventory.append(row)
    if not eligible:
        continue
    age = f["age"].to_numpy(float)
    lp = logit(p[d])
    rng = np.random.default_rng(SEED)
    boot_u, boot_a, boot_d = [], [], []
    for _ in range(N_BOOT):
        i = stratified_boot_indices(y, rng)
        u, a = auc(y[i], lp[i]), adjusted_auc(y[i], lp[i], age[i])
        boot_u.append(u); boot_a.append(a); boot_d.append(a - u)
    u, a = auc(y, lp), adjusted_auc(y, lp, age)
    adjusted.append({"dataset_id": d, "category": cat, "n_case": int(y.sum()), "n_control": int((1 - y).sum()),
                     "age_gap_years": row["age_case_mean"] - row["age_control_mean"],
                     "age_hedges_g": hedges_g(age[y == 1], age[y == 0]), "auc_age_alone": auc(y, age),
                     "corr_score_age_controls": np.corrcoef(age[y == 0], lp[y == 0])[0, 1],
                     "auc_unadjusted": u, "unadj_low": ci(boot_u)[0], "unadj_high": ci(boot_u)[1],
                     "auc_age_adjusted": a, "adj_low": ci(boot_a)[0], "adj_high": ci(boot_a)[1],
                     "change": a - u, "change_low": ci(boot_d)[0], "change_high": ci(boot_d)[1]})
inventory = pd.DataFrame(inventory)
adjusted = pd.DataFrame(adjusted)
inventory.to_csv(out / "age_inventory.csv", index=False)
adjusted.to_csv(out / "age_adjusted_auc.csv", index=False)
by_cat = adjusted.groupby("category")[["auc_unadjusted", "auc_age_adjusted", "change"]].agg(["mean", "median", "count"])
by_cat.to_csv(out / "age_adjusted_by_category.csv")
pd.set_option("display.width", 250)
print(inventory.round(1).to_string(index=False))
print(adjusted.round(3).to_string(index=False))
print(by_cat.round(3))
