"""Robustness table of the manuscript: the main results repeated after removing what could bias them.

Exploratory, post hoc. Each row answers one question:

1. Do the women of GSE226151 (Zuo) explain its low AUC?  -> AUC of the frozen model in men and women separately.
2. Does the unknown muscle of GSE226151 change the generalization test?  -> pooled AUC of the four
   independent sarcopenia cohorts with and without GSE226151 (same pooling and bootstrap as Experiment B3).
3. Does GSE226151 change the comparison between categories?  -> median AUC of aging and of disease-related
   weakness minus that of sarcopenia, exact Mann-Whitney between cohorts, Holm over the two comparisons.
4. Same as 3 without GSE174106 (LeanMass), which defines sarcopenia by the loss of lean mass.

Inputs:  results/transfer_panel/table2_transfer.csv and the processed cohorts used by Experiment B.
Outputs: results/robustness/robustness_table.csv
Run:     python scripts/exploratory/robustness_table.py   (under a minute)
"""

from __future__ import annotations

import pandas as pd
from scipy.stats import mannwhitneyu

import transcomp_r.experiments.extension as ex
from transcomp_r.experiments.common import pool, transfer_auc
from transcomp_r.utils.paths import RESULTS_DIR, ensure_dir

ZUO, LEAN = "GSE226151", "GSE174106"
OUT = RESULTS_DIR / "robustness"


def pooled_auc(drop: str | None) -> dict:
    """Frozen PC3+PC4+PC6 model trained in GSE111016, applied to the pooled independent cohorts."""
    cfg = ex.load_analysis_config()["extension"]
    q = ex.load_published_mouse_loadings()
    discovery = ex.project_cohort(ex.DISCOVERY_ID, q)
    compared_only = bool(cfg.get("new_cohorts_compared_groups_only", True))
    cohorts = [ex.project_cohort(r.dataset_id, q) for r in ex.datasets_for_experiment("B", role="validation")]
    cohorts += [ex.project_cohort(r.dataset_id, q, restrict_preprocessing=compared_only)
                for r in ex.datasets_for_experiment("B", role="extension")]
    kept = [c for c in cohorts if c.dataset_id != drop]
    name = "pooled_without_" + drop if drop else "pooled_four_cohorts"
    return transfer_auc(discovery, pool(kept, name), cfg["fixed_pcs"], cfg["bootstrap_seed"])


def category_test(panel: pd.DataFrame, drop: str | None) -> list[dict]:
    """Median AUC difference from sarcopenia, exact Mann-Whitney between cohorts, Holm over the two tests."""
    sarcopenia = panel[(panel.category == "sarcopenia") & (panel.dataset_id != drop)].transfer_auc
    rows = []
    for category in ("ageing", "disease_related_weakness"):
        other = panel[panel.category == category].transfer_auc
        rows.append({"category": category, "difference": other.median() - sarcopenia.median(),
                     "p_two_sided": mannwhitneyu(other, sarcopenia, method="exact").pvalue,
                     "n_category": len(other), "n_sarcopenia": len(sarcopenia)})
    low, high = sorted(r["p_two_sided"] for r in rows)
    for r in rows:
        r["p_holm"] = min(1.0, 2 * low) if r["p_two_sided"] == low else max(2 * low, high)
    return rows


def main() -> None:
    ensure_dir(OUT)
    table = pd.read_csv(RESULTS_DIR / "transfer_panel" / "table2_transfer.csv")
    panel = table[table.stratum == "all"]
    rows = []

    zuo = table[table.dataset_id == ZUO].set_index("stratum")
    for stratum in ("all", "men only", "women only"):
        z = zuo.loc[stratum]
        rows.append({"question": "1 sex in Zuo", "analysis": stratum, "estimate": z.transfer_auc,
                     "ci_low": z.auc_ci_low, "ci_high": z.auc_ci_high, "n_case": z.n_case, "n_control": z.n_control})

    for drop in (None, ZUO):
        r = pooled_auc(drop)
        rows.append({"question": "2 pooled AUC", "analysis": "without " + drop if drop else "four cohorts",
                     "estimate": r["auc"], "ci_low": r["auc_ci_low"], "ci_high": r["auc_ci_high"],
                     "n_case": r["n_case"], "n_control": r["n_control"]})

    for drop, question in ((None, "3-4 all cohorts"), (ZUO, "3 without Zuo"), (LEAN, "4 without LeanMass")):
        for t in category_test(panel, drop):
            rows.append({"question": question, "analysis": t["category"] + " - sarcopenia", "estimate": t["difference"],
                         "p_two_sided": t["p_two_sided"], "p_holm": t["p_holm"],
                         "n_case": t["n_category"], "n_control": t["n_sarcopenia"]})

    out = pd.DataFrame(rows)
    out.to_csv(OUT / "robustness_table.csv", index=False)
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
