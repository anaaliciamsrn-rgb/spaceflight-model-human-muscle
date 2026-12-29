"""Experiment 8 (added on 4 Dec 2026): precision of the external test.

No success threshold was fixed before Part 2 was run, and none is created here. This script only
describes what the test could and could not detect, given its sample sizes:

  1. minimum detectable AUC: the smallest true AUC that a two-sided test of AUC = 0.5
     (alpha = 0.05) detects with 80% power, using the Hanley-McNeil (1982) variance;
  2. a simulation check of the same quantity under a binormal model with equal variances;
  3. which reference values lie outside the observed 95% confidence intervals.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import optimize, stats

from common import OUT

RESULTS = OUT / "exp8_precision"
ALPHA, POWER = 0.05, 0.80
TESTS = {  # name: (cases, controls, observed AUC, CI low, CI high) from the main analysis
    "Four sarcopenia cohorts together": (57, 91, 0.552, 0.454, 0.643),
    "Two new cohorts together (Zuo, Perez)": (44, 49, 0.54, 0.42, 0.66),
    "Zuo": (20, 20, 0.4625, 0.275, 0.640),
    "Perez": (24, 29, 0.588, 0.428, 0.737),
    "Hertfordshire": (4, 28, 0.723, 0.464, 0.929),
    "Jamaica": (9, 14, 0.563, 0.317, 0.786),
}
REFERENCES = {"in-sample AUC in Singapore": 0.72, "nested cross-validated AUC in Singapore": 0.61}


def hanley_se(a: float, n1: int, n0: int) -> float:
    q1, q2 = a / (2 - a), 2 * a * a / (1 + a)
    return float(np.sqrt((a * (1 - a) + (n1 - 1) * (q1 - a * a) + (n0 - 1) * (q2 - a * a)) / (n1 * n0)))


def min_detectable_auc(n1: int, n0: int) -> float:
    z_a, z_b = stats.norm.ppf(1 - ALPHA / 2), stats.norm.ppf(POWER)
    se0 = hanley_se(0.5, n1, n0)
    return float(optimize.brentq(lambda a: (a - 0.5) - z_a * se0 - z_b * hanley_se(a, n1, n0), 0.5001, 0.999))


def simulated_power(auc: float, n1: int, n0: int, reps: int = 4000, seed: int = 2026) -> float:
    rng = np.random.default_rng(seed)
    delta = np.sqrt(2) * stats.norm.ppf(auc)  # binormal, equal variances
    hits = 0
    for _ in range(reps):
        x1, x0 = rng.normal(delta, 1, n1), rng.normal(0, 1, n0)
        hits += stats.mannwhitneyu(x1, x0, alternative="two-sided").pvalue < ALPHA
    return hits / reps


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, (n1, n0, a, lo, hi) in TESTS.items():
        mda = min_detectable_auc(n1, n0)
        rows.append({"test": name, "cases": n1, "controls": n0, "observed_auc": a, "ci_low": lo, "ci_high": hi,
                     "min_detectable_auc_80pct": round(mda, 3),
                     "simulated_power_at_mda": simulated_power(mda, n1, n0),
                     "simulated_power_at_0.65": simulated_power(0.65, n1, n0),
                     "simulated_power_at_0.72": simulated_power(0.72, n1, n0),
                     **{f"excludes {k} ({v})": v > hi for k, v in REFERENCES.items()}})
    table = pd.DataFrame(rows)
    table.to_csv(RESULTS / "precision.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 20):
        print(table.to_string(index=False))


if __name__ == "__main__":
    main()
