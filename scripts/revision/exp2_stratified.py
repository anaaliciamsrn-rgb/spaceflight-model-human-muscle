"""Experiment 2 (PLAN.md): stratified AUC and random-effects meta-analysis of the frozen model in sarcopenia."""

import numpy as np
import pandas as pd
from scipy import stats

from common import (GENERALIZATION, N_BOOT, OUT, SEED, auc, ci, frozen_probabilities, load, sample_info,
                    stratified_boot_indices)

out = OUT / "exp2_stratified"
out.mkdir(parents=True, exist_ok=True)
cohorts, category = load()
p = frozen_probabilities(cohorts)
info = sample_info(cohorts)


def hanley_mcneil_se(a: float, n1: int, n0: int) -> float:
    q1, q2 = a / (2 - a), 2 * a * a / (1 + a)
    return float(np.sqrt((a * (1 - a) + (n1 - 1) * (q1 - a * a) + (n0 - 1) * (q2 - a * a)) / (n1 * n0)))


def expit(x):
    return 1 / (1 + np.exp(-x))


def per_cohort(ids):
    rows = []
    for d in ids:
        y = info[d]["y"].to_numpy()
        a = auc(y, p[d])
        n1, n0 = int(y.sum()), int((1 - y).sum())
        se = hanley_mcneil_se(a, n1, n0)
        rows.append({"dataset_id": d, "n_case": n1, "n_control": n0, "auc": a, "se_hm": se,
                     "logit_auc": np.log(a / (1 - a)), "se_logit": se / (a * (1 - a))})
    return pd.DataFrame(rows)


def stratified_auc(ids, rng=None):
    num = den = 0.0
    for d in ids:
        y, s = info[d]["y"].to_numpy(), p[d]
        if rng is not None:
            i = stratified_boot_indices(y, rng)
            y, s = y[i], s[i]
        w = y.sum() * (1 - y).sum()
        num += w * auc(y, s)
        den += w
    return num / den


def pooled_auc(ids, rng=None):
    """The paper's pooled AUC (all cross-cohort pairs), for comparison."""
    y = np.concatenate([info[d]["y"].to_numpy() for d in ids])
    s = np.concatenate([p[d] for d in ids])
    if rng is not None:
        i = stratified_boot_indices(y, rng)
        y, s = y[i], s[i]
    return auc(y, s)


def meta(t: pd.DataFrame) -> dict:
    yv, v = t["logit_auc"].to_numpy(), t["se_logit"].to_numpy() ** 2
    k = len(yv)
    w = 1 / v
    fe = (w * yv).sum() / w.sum()
    q = (w * (yv - fe) ** 2).sum()
    c = w.sum() - (w ** 2).sum() / w.sum()
    tau2 = max(0.0, (q - (k - 1)) / c)
    ws = 1 / (v + tau2)
    re = (ws * yv).sum() / ws.sum()
    se_dl = np.sqrt(1 / ws.sum())
    # Hartung-Knapp-Sidik-Jonkman variance, with t(k-1)
    hk = np.sqrt((ws * (yv - re) ** 2).sum() / ((k - 1) * ws.sum()))
    tcrit = stats.t.ppf(0.975, k - 1)
    pi_half = stats.t.ppf(0.975, k - 2) * np.sqrt(tau2 + hk ** 2) if k > 2 else np.nan
    return {"k": k,
            "fixed_auc": expit(fe), "fixed_low": expit(fe - 1.96 / np.sqrt(w.sum())),
            "fixed_high": expit(fe + 1.96 / np.sqrt(w.sum())),
            "re_auc": expit(re), "re_dl_low": expit(re - 1.96 * se_dl), "re_dl_high": expit(re + 1.96 * se_dl),
            "re_hksj_low": expit(re - tcrit * hk), "re_hksj_high": expit(re + tcrit * hk),
            "re_hksj_p": 2 * stats.t.sf(abs(re / hk), k - 1) if hk > 0 else np.nan,
            "Q": q, "Q_p": stats.chi2.sf(q, k - 1), "I2_pct": max(0.0, (q - (k - 1)) / q * 100) if q > 0 else 0.0,
            "tau2": tau2, "pi_low": expit(re - pi_half), "pi_high": expit(re + pi_half)}


sets = {"four cohorts (paper)": GENERALIZATION,
        "five cohorts (+GSE174106)": GENERALIZATION + ["GSE174106"],
        "outside training study cluster (Zuo + Perez)": ["GSE226151", "GSE167186"],
        "outside training cluster + GSE174106": ["GSE226151", "GSE167186", "GSE174106"]}
summary = []
for name, ids in sets.items():
    rng = np.random.default_rng(SEED)
    boot_s = [stratified_auc(ids, rng) for _ in range(N_BOOT)]
    rng = np.random.default_rng(SEED)
    boot_p = [pooled_auc(ids, rng) for _ in range(N_BOOT)]
    row = {"set": name, "cohorts": ", ".join(ids),
           "pooled_auc": pooled_auc(ids), "pooled_low": ci(boot_p)[0], "pooled_high": ci(boot_p)[1],
           "stratified_auc": stratified_auc(ids), "stratified_low": ci(boot_s)[0], "stratified_high": ci(boot_s)[1]}
    if len(ids) >= 3:
        row.update(meta(per_cohort(ids)))
    summary.append(row)
summary = pd.DataFrame(summary)
summary.to_csv(out / "summary.csv", index=False)
per_cohort(GENERALIZATION + ["GSE174106"]).to_csv(out / "per_cohort.csv", index=False)

loo = []
for left in GENERALIZATION:
    ids = [d for d in GENERALIZATION if d != left]
    rng = np.random.default_rng(SEED)
    boot = [stratified_auc(ids, rng) for _ in range(N_BOOT)]
    loo.append({"left_out": left, "stratified_auc": stratified_auc(ids), "low": ci(boot)[0], "high": ci(boot)[1],
                **{f"re_{k}": v for k, v in meta(per_cohort(ids)).items() if k in ("re_auc", "re_hksj_low", "re_hksj_high", "I2_pct")}})
loo = pd.DataFrame(loo)
loo.to_csv(out / "leave_one_cohort_out.csv", index=False)
pd.set_option("display.width", 250)
print(per_cohort(GENERALIZATION + ["GSE174106"]).round(3).to_string(index=False))
print(summary.drop(columns="cohorts").round(3).T.to_string())
print(loo.round(3).to_string(index=False))
