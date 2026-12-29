"""Does leaving PC2 out change the external test? (Sensitivity analysis added on 04/12.)

Exploratory, post hoc, written after the main results were known. The frozen model of the manuscript uses
PC3+PC4+PC6. Here the same procedure (logistic model fitted in GSE111016, applied unchanged to the four
independent sarcopenia cohorts, same bootstrap) is repeated with the four components of the published
regression, PC2+PC3+PC4+PC6, next to the three-component model as a check that the numbers match the paper.

Outputs: results/revision/four_component_sensitivity.csv
Run:     python scripts/revision/four_component_sensitivity.py   (under a minute)
"""

from __future__ import annotations

import pandas as pd

import transcomp_r.experiments.extension as ex
from transcomp_r.experiments.common import pool, transfer_auc
from transcomp_r.utils.paths import RESULTS_DIR, ensure_dir

ZUO = "GSE226151"
MODELS = {"three components (paper)": ["PC3", "PC4", "PC6"], "four components (with PC2)": ["PC2", "PC3", "PC4", "PC6"]}


def main() -> None:
    cfg = ex.load_analysis_config()["extension"]
    q = ex.load_published_mouse_loadings()
    discovery = ex.project_cohort(ex.DISCOVERY_ID, q)
    compared_only = bool(cfg.get("new_cohorts_compared_groups_only", True))
    cohorts = [ex.project_cohort(r.dataset_id, q) for r in ex.datasets_for_experiment("B", role="validation")]
    cohorts += [ex.project_cohort(r.dataset_id, q, restrict_preprocessing=compared_only)
                for r in ex.datasets_for_experiment("B", role="extension")]
    tests = {c.dataset_id: c for c in cohorts}
    tests["pooled four cohorts"] = pool(cohorts, "pooled four cohorts")
    tests["pooled without Zuo"] = pool([c for c in cohorts if c.dataset_id != ZUO], "pooled without Zuo")
    rows = []
    for model, pcs in MODELS.items():
        for name, test in tests.items():
            r = transfer_auc(discovery, test, pcs, cfg["bootstrap_seed"])
            rows.append({"model": model, "test": name, "auc": r["auc"], "ci_low": r["auc_ci_low"],
                         "ci_high": r["auc_ci_high"], "n_case": r["n_case"], "n_control": r["n_control"]})
    out = pd.DataFrame(rows)
    ensure_dir(RESULTS_DIR / "revision")
    out.to_csv(RESULTS_DIR / "revision" / "four_component_sensitivity.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
