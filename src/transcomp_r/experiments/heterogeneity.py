"""Cross-cohort heterogeneity of the component-sarcopenia association.

Follow-up to Experiment B, requested after it showed that the components
selected by the paper's procedure differ between cohorts. Uses the same five
projected cohorts (sarcopenia vs older controls) as Experiment B and the same
preprocessing settings; nothing here changes the replication.

H1  Per-component random-effects meta-analysis of Hedges' g across cohorts
    (all five, and the four independent of the discovery cohort), with
    Cochran's Q, I^2 and tau^2. A component with a significant pooled effect
    and low heterogeneity would be a candidate consistent ("translatable")
    component.
H2  Cohort x component interaction likelihood-ratio tests in a pooled
    logistic model (scores standardised within cohort): is the association
    different between cohorts?
H3  Stability selection: selection probability of every component in each
    cohort under 80 % subsampling of the repeated-LASSO rule.
H4  Cross-cohort generalisation: components selected in one cohort, model
    fitted there, applied unchanged to every other cohort (AUC, 95 % CI).

Outputs: results/heterogeneity/
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from transcomp_r.analysis.heterogeneity import (
    hedges_g_variance,
    interaction_lrt,
    random_effects_meta,
    selection_stability,
)
from transcomp_r.analysis.selection import lasso_logistic_selection
from transcomp_r.analysis.statistics import add_multiple_testing, bootstrap_auc_ci, transfer_scores
from transcomp_r.analysis.transcomp import load_published_mouse_loadings
from transcomp_r.data.human import CASE
from transcomp_r.data.registry import get_dataset
from transcomp_r.experiments.common import (
    ProjectedCohort,
    component_tests,
    project_cohort,
    round_frame,
    write_run_metadata,
)
from transcomp_r.utils.config import load_analysis_config
from transcomp_r.utils.paths import HETEROGENEITY_DIR, ensure_dir

COHORTS = ["GSE111016", "GSE111006", "GSE111010", "GSE226151", "GSE167186"]
DISCOVERY_ID = "GSE111016"
MIN_CASES_FOR_SELECTION = 9  # 80 % subsamples must still allow stratified 5-fold CV


def _project_all(q_mouse: pd.DataFrame) -> list[ProjectedCohort]:
    """Project every cohort of the heterogeneity analysis into the mouse component space."""
    compared_only = bool(load_analysis_config()["extension"].get("new_cohorts_compared_groups_only", True))
    return [project_cohort(d, q_mouse,
                           restrict_preprocessing=compared_only and get_dataset(d).role == "extension")
            for d in COHORTS]


def _standardise(cohort: ProjectedCohort) -> pd.DataFrame:
    """Z-score each component across the cohort's samples so effect sizes are comparable between cohorts."""
    return (cohort.scores - cohort.scores.mean()) / cohort.scores.std(ddof=1)


def meta_analysis(cohorts: list[ProjectedCohort], label: str) -> pd.DataFrame:
    """H1 for one set of cohorts."""
    tests = pd.concat([component_tests(c) for c in cohorts])
    rows = []
    for component in cohorts[0].scores.columns:
        subset = tests.loc[[component]]
        variances = [hedges_g_variance(g, a, b) for g, a, b in
                     zip(subset["hedges_g"], subset["n_case"], subset["n_control"])]
        result = random_effects_meta(subset["hedges_g"].values, np.array(variances))
        rows.append({"component": component, "cohort_set": label, "pooled_hedges_g": result.pooled,
                     "ci_low": result.ci_low, "ci_high": result.ci_high, "z": result.z,
                     "p_value": result.p_value, "cochran_q": result.q_statistic, "q_p_value": result.q_p_value,
                     "i_squared": result.i_squared, "tau_squared": result.tau_squared,
                     "n_cohorts": result.n_studies,
                     "cohort_effects": "; ".join(f"{d}:{g:+.2f}" for d, g in zip(subset["dataset_id"],
                                                                                  subset["hedges_g"]))})
    return add_multiple_testing(pd.DataFrame(rows), "p_value")


def interaction_tests(cohorts: list[ProjectedCohort], label: str, fixed: list[str]) -> pd.DataFrame:
    """H2 for one set of cohorts: each component alone, then the paper's set jointly."""
    scores = pd.concat([_standardise(c) for c in cohorts])
    labels = pd.concat([c.labels for c in cohorts])
    cohort = pd.concat([pd.Series(c.dataset_id, index=c.scores.index) for c in cohorts])
    rows = [{"components": pc, "cohort_set": label, **interaction_lrt(scores, labels, cohort, [pc])}
            for pc in scores.columns]
    rows.append({"components": "+".join(fixed), "cohort_set": label,
                 **interaction_lrt(scores, labels, cohort, fixed)})
    return pd.DataFrame(rows)


def cross_cohort_matrix(cohorts: list[ProjectedCohort], seed: int) -> pd.DataFrame:
    """H4: select in one cohort, test unchanged in every other cohort."""
    lasso = load_analysis_config()["lasso_selection"]
    standardised = {c.dataset_id: _standardise(c) for c in cohorts}
    rows = []
    for source in cohorts:
        if source.n_case < MIN_CASES_FOR_SELECTION:
            continue
        selection = lasso_logistic_selection(
            standardised[source.dataset_id], source.labels, n_repeats=lasso["n_repeats"],
            n_folds=lasso["n_folds"], seed=lasso["seed"], c_grid=np.logspace(*lasso["c_grid_log10"]),
            selection_fraction=lasso["selection_fraction"])
        chosen = selection.selected_pcs or list(source.scores.columns)
        for target in cohorts:
            if target.dataset_id == source.dataset_id:
                continue
            probabilities = transfer_scores(standardised[source.dataset_id], source.labels,
                                            standardised[target.dataset_id], chosen)
            y = (target.labels == CASE).astype(int).values
            auc, low, high = bootstrap_auc_ci(y, probabilities, n_resamples=1000, seed=seed)
            rows.append({"selected_in": source.dataset_id, "components_selected": "+".join(chosen),
                         "tested_in": target.dataset_id, "auc": auc, "auc_ci_low": low, "auc_ci_high": high,
                         "n_case": target.n_case, "n_control": target.n_control})
    return pd.DataFrame(rows)


def run(verbose: bool = True) -> dict[str, pd.DataFrame]:
    """Run H1-H4 and write results/heterogeneity/."""
    out = ensure_dir(HETEROGENEITY_DIR)
    config = load_analysis_config()
    fixed = config["extension"]["fixed_pcs"]
    settings = config["heterogeneity"]
    say = print if verbose else (lambda *args, **kwargs: None)

    q_mouse = load_published_mouse_loadings()
    cohorts = _project_all(q_mouse)
    independent = [c for c in cohorts if c.dataset_id != DISCOVERY_ID]

    say("H1  Random-effects meta-analysis of Hedges' g per component")
    meta = pd.concat([meta_analysis(cohorts, "all five cohorts"),
                      meta_analysis(independent, "four independent cohorts")])
    say(meta[["component", "cohort_set", "pooled_hedges_g", "p_value", "i_squared", "q_p_value"]]
        .round(3).to_string(index=False))

    say("\nH2  Cohort x component interaction (likelihood-ratio tests)")
    interactions = pd.concat([interaction_tests(cohorts, "all five cohorts", fixed),
                              interaction_tests(independent, "four independent cohorts", fixed)])
    say(interactions[["components", "cohort_set", "lr_statistic", "df", "p_value"]].round(4).to_string(index=False))

    say("\nH4  Cross-cohort generalisation of each cohort's own selection")
    matrix = cross_cohort_matrix(cohorts, seed=config["extension"]["bootstrap_seed"])
    say(matrix[["selected_in", "components_selected", "tested_in", "auc", "auc_ci_low", "auc_ci_high"]]
        .round(3).to_string(index=False))

    say(f"\nH3  Stability selection ({settings['n_subsamples']} subsamples of "
        f"{int(settings['subsample_fraction'] * 100)} %, {settings['lasso_repeats']} LASSO repeats each)")
    stability = []
    for cohort in cohorts:
        if cohort.n_case < MIN_CASES_FOR_SELECTION:
            say(f"    {cohort.dataset_id}: skipped ({cohort.n_case} cases is too few for subsampled 5-fold CV)")
            continue
        table = selection_stability(_standardise(cohort), cohort.labels, n_subsamples=settings["n_subsamples"],
                                    fraction=settings["subsample_fraction"],
                                    lasso_repeats=settings["lasso_repeats"], seed=settings["seed"])
        stability.append(table.assign(dataset_id=cohort.dataset_id))
        say(f"    {cohort.dataset_id}: " + ", ".join(f"{pc} {p:.2f}" for pc, p in
                                                     table["selection_probability"].items()))
    stability = pd.concat(stability)
    stability.index.name = "component"

    outputs = {"h1_meta_analysis": meta, "h2_interaction_tests": interactions,
               "h3_selection_stability": stability, "h4_cross_cohort_generalisation": matrix}
    for name, table in outputs.items():
        round_frame(table).to_csv(out / f"{name}.csv", index=name == "h3_selection_stability")
    write_run_metadata(out, {"experiment": "Heterogeneity follow-up (H1-H4)", "cohorts": COHORTS})
    say(f"\nOutputs written to {out}")
    return outputs
