"""Experiment B -- the identical pipeline extended with two new human cohorts.

New cohorts (configs/datasets.yaml, role "extension"): GSE226151 and
GSE167186. Nothing about the pipeline changes: same published Q_mouse, same
preprocessing (low-count filter, log2(x+1), per-gene z-score within cohort),
same projection, same LASSO and GLM settings (configs/analysis.yaml).

Group handling in the new cohorts (supervisor request, 2026-10-12): only the
two compared groups are kept BEFORE preprocessing, so intermediate or extra
groups (pre-sarcopenia, young healthy, unclassified) never influence the
low-count filter or the per-gene z-score. This is controlled by
`extension.new_cohorts_compared_groups_only` in configs/analysis.yaml. The
previous choice (z-score over the whole GEO series, mirroring the order of
operations the authors used for their own cohorts) is kept as sensitivity C1.

Pre-specified primary analyses
------------------------------
B1  Each new cohort, primary comparison (sarcopenia vs healthy older
    controls): GLM on the FIXED components PC3+PC4+PC6 reported by the paper,
    no re-selection; per-component tests; transfer AUC of the model fitted on
    the discovery cohort.
B2  Each new cohort analysed as its own discovery cohort with the full
    pipeline (repeated LASSO -> GLM on the selected components) plus nested
    cross-validated AUC. These GLM p-values carry the same selective-inference
    optimism as the paper's.
B3  Extended independent validation: the two original validation cohorts plus
    the two new cohorts, pooled; fixed PC3+PC4+PC6 GLM, per-component tests,
    transfer AUC, sign concordance with the discovery cohort.
B4  Pooled discovery: the paper's selection procedure run on all five human
    cohorts together, plus nested cross-validated AUC.

Only sarcopenia vs healthy older controls is analysed. The extra groups of
the new cohorts (pre-sarcopenia, young healthy) are not part of Experiment B;
an exploratory look at them is in scripts/exploratory/extra_group_contrasts.py.

Sensitivity analyses (OPTIONAL IMPROVEMENTS, category C -- not part of B)
------------------------------------------------------------------------
C1  the alternative group handling: z-score over the whole GEO series
    (all groups) instead of only the two compared groups.
C2  Pooled GLM with scores standardised within each cohort and cohort fixed
    effects (projected-score scale depends on the number of shared genes).
C3  GLM adjusted for age and sex in the new cohorts (cases are older).

Outputs: results/extension/ (B) and results/extension/sensitivity/ (C).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from transcomp_r.analysis.nested_cv import nested_cv_auc
from transcomp_r.analysis.selection import glm_significance, lasso_logistic_selection
from transcomp_r.analysis.statistics import add_multiple_testing, sign_test, two_sample_power
from transcomp_r.analysis.transcomp import load_published_mouse_loadings
from transcomp_r.data.registry import datasets_for_experiment
from transcomp_r.experiments.common import (
    ProjectedCohort,
    cohort_summary,
    component_tests,
    fixed_component_glm,
    pool,
    project_cohort,
    round_frame,
    sign_label,
    transfer_auc,
    write_run_metadata,
)
from transcomp_r.utils.config import load_analysis_config
from transcomp_r.utils.paths import EXTENSION_DIR, ensure_dir

DISCOVERY_ID = "GSE111016"


def _lasso_then_glm(cohort: ProjectedCohort) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The paper's discovery procedure applied to `cohort`."""
    config = load_analysis_config()
    lasso = config["lasso_selection"]
    selection = lasso_logistic_selection(
        cohort.scores, cohort.labels, n_repeats=lasso["n_repeats"], n_folds=lasso["n_folds"],
        seed=lasso["seed"], c_grid=np.logspace(*lasso["c_grid_log10"]),
        selection_fraction=lasso["selection_fraction"],
    )
    frequency = selection.frequency.to_frame("nonzero_in_repeats").assign(
        n_repeats=selection.n_repeats, dataset_id=cohort.dataset_id)
    frequency["selected"] = frequency.index.isin(selection.selected_pcs)
    frequency.index.name = "component"
    glm = glm_significance(cohort.scores, cohort.labels, selection.selected_pcs,
                           alpha=config["glm"]["alpha"]).assign(dataset_id=cohort.dataset_id)
    return frequency, glm


def _nested(cohort: ProjectedCohort) -> dict[str, float]:
    """Nested-CV AUC summary for one cohort, using the settings in configs/analysis.yaml."""
    settings = load_analysis_config()["extension"]["nested_cv"]
    result = nested_cv_auc(cohort.scores, cohort.labels, n_outer_folds=settings["n_outer_folds"],
                           n_repeats=settings["n_repeats"], lasso_repeats=settings["lasso_repeats"],
                           seed=settings["seed"])
    return {"dataset_id": cohort.dataset_id, "auc_nested": result.auc_nested,
            "auc_naive": result.auc_naive, "optimism": result.optimism,
            "n_outer_folds_scored": len(result.auc_per_fold), "n_case": cohort.n_case,
            "n_control": cohort.n_control,
            **{f"selection_stability_{pc}": v for pc, v in result.selection_stability.items()}}


def sign_concordance(
    reference_glm: pd.DataFrame, cohorts: list[ProjectedCohort], components: list[str]
) -> pd.DataFrame:
    """Does each cohort's fixed-component GLM coefficient share the discovery sign?"""
    rows = []
    for cohort in cohorts:
        glm = glm_significance(cohort.scores, cohort.labels, components)
        for component in components:
            reference = float(reference_glm.loc[component, "coef"])
            rows.append({
                "dataset_id": cohort.dataset_id, "component": component,
                "discovery_sign": sign_label(reference), "cohort_sign": sign_label(glm.loc[component, "coef"]),
                "concordant": bool(np.sign(reference) == np.sign(glm.loc[component, "coef"])),
                "cohort_p_value": glm.loc[component, "p_value"],
                "n_case": cohort.n_case, "n_control": cohort.n_control,
            })
    return pd.DataFrame(rows)


def standardised_pool(cohorts: list[ProjectedCohort], name: str) -> tuple[ProjectedCohort, pd.DataFrame]:
    """C2: z-score component scores within each cohort, return cohort dummies."""
    scaled = []
    for cohort in cohorts:
        scores = (cohort.scores - cohort.scores.mean()) / cohort.scores.std(ddof=1)
        scaled.append(ProjectedCohort(cohort.dataset_id, cohort.comparison, scores, cohort.labels,
                                      cohort.metadata, cohort.genes_shared))
    pooled = pool(scaled, name)
    dummies = pd.get_dummies(pooled.metadata["dataset_id"], drop_first=True, dtype=float)
    dummies.index = pooled.scores.index
    return pooled, dummies


def run(verbose: bool = True) -> dict[str, pd.DataFrame]:
    """Run Experiment B (and the labelled sensitivity analyses)."""
    out = ensure_dir(EXTENSION_DIR)
    sensitivity_dir = ensure_dir(EXTENSION_DIR / "sensitivity")
    config = load_analysis_config()
    fixed = config["extension"]["fixed_pcs"]
    seed = config["extension"]["bootstrap_seed"]
    say = print if verbose else (lambda *args, **kwargs: None)

    q_mouse = load_published_mouse_loadings()
    discovery = project_cohort(DISCOVERY_ID, q_mouse)
    original_validation = [project_cohort(r.dataset_id, q_mouse)
                           for r in datasets_for_experiment("B", role="validation")]
    compared_only = bool(config["extension"].get("new_cohorts_compared_groups_only", True))
    new = [project_cohort(r.dataset_id, q_mouse, restrict_preprocessing=compared_only)
           for r in datasets_for_experiment("B", role="extension")]
    for cohort in new:
        say(f"{cohort.dataset_id}: {cohort.comparison}; {cohort.n_case} cases / {cohort.n_control} "
            f"controls; {cohort.genes_shared} of {q_mouse.shape[0]} Q_mouse genes shared")

    # B1 -------------------------------------------------------------------
    say("\nB1  New cohorts, fixed components " + "+".join(fixed) + " (no re-selection)")
    b1_glm = pd.concat([fixed_component_glm(c, fixed) for c in new])
    b1_tests = pd.concat([component_tests(c) for c in new])
    b1_transfer = pd.DataFrame([transfer_auc(discovery, c, fixed, seed) for c in new])
    say(b1_glm[["dataset_id", "coef", "p_value", "n_case", "n_control"]].round(4).to_string())
    say(b1_tests.loc[fixed, ["dataset_id", "hedges_g", "mannwhitney_p"]].round(3).to_string())
    say(b1_transfer[["test", "auc", "auc_ci_low", "auc_ci_high"]].round(3).to_string())

    # B2 -------------------------------------------------------------------
    say("\nB2  Full pipeline (LASSO -> GLM) with each new cohort as its own discovery cohort")
    b2 = [_lasso_then_glm(c) for c in new]
    b2_frequency = pd.concat([f for f, _ in b2])
    b2_glm = pd.concat([g for _, g in b2])
    b2_nested = pd.DataFrame([_nested(c) for c in new])
    say(b2_frequency[b2_frequency["selected"]][["dataset_id", "nonzero_in_repeats"]].to_string())
    say(b2_glm[["dataset_id", "coef", "p_value"]].round(4).to_string() if not b2_glm.empty
        else "    no component selected in either cohort")
    say(b2_nested[["dataset_id", "auc_nested", "auc_naive"]].round(3).to_string(index=False))

    # B3 -------------------------------------------------------------------
    say("\nB3  Extended independent validation (original validation + new cohorts)")
    extended_validation = pool([*original_validation, *new], "extended_validation_pooled")
    b3_glm = fixed_component_glm(extended_validation, fixed)
    b3_tests = component_tests(extended_validation)
    b3_transfer = pd.DataFrame([transfer_auc(discovery, extended_validation, fixed, seed)])
    discovery_fixed = glm_significance(discovery.scores, discovery.labels, fixed)
    concordance = sign_concordance(discovery_fixed, [*original_validation, *new], fixed)
    say(b3_glm[["coef", "p_value", "n_case", "n_control"]].round(4).to_string())
    say(b3_transfer[["auc", "auc_ci_low", "auc_ci_high", "n_case", "n_control"]].round(3).to_string(index=False))
    say(concordance[["dataset_id", "component", "discovery_sign", "cohort_sign", "cohort_p_value"]]
        .round(4).to_string(index=False))

    # B4 -------------------------------------------------------------------
    say("\nB4  Pooled discovery: paper's selection procedure on all five cohorts")
    all_cohorts = pool([discovery, *original_validation, *new], "all_cohorts_pooled")
    b4_frequency, b4_glm = _lasso_then_glm(all_cohorts)
    b4_nested = pd.DataFrame([_nested(all_cohorts)])
    say(b4_frequency[["nonzero_in_repeats", "selected"]].to_string())
    say(b4_glm[["coef", "p_value", "n_case", "n_control"]].round(4).to_string())
    say(b4_nested[["auc_nested", "auc_naive"]].round(3).to_string(index=False))

    # Power of the validation sets to detect the discovery effect sizes.
    discovery_tests = component_tests(discovery)
    original_pool = pool(original_validation, "original_validation_pooled")
    power = pd.DataFrame([{
        "component": pc,
        "discovery_hedges_g": discovery_tests.loc[pc, "hedges_g"],
        "power_original_validation": two_sample_power(discovery_tests.loc[pc, "hedges_g"],
                                                      original_pool.n_case, original_pool.n_control),
        "power_extended_validation": two_sample_power(discovery_tests.loc[pc, "hedges_g"],
                                                      extended_validation.n_case, extended_validation.n_control),
        "n_case_original": original_pool.n_case, "n_control_original": original_pool.n_control,
        "n_case_extended": extended_validation.n_case, "n_control_extended": extended_validation.n_control,
    } for pc in fixed]).set_index("component")

    # Multiple-testing adjustment within each primary family.
    b1_glm = add_multiple_testing(b1_glm.reset_index(), "p_value").set_index("component")
    b3_glm = add_multiple_testing(b3_glm.reset_index(), "p_value").set_index("component")

    # C1-C3 sensitivity ----------------------------------------------------
    say("\nC   Sensitivity analyses (optional improvements, not part of Experiment B)")
    alternative = [project_cohort(c.dataset_id, q_mouse, restrict_preprocessing=not compared_only) for c in new]
    c1_label = ("C1 z-score over the whole GEO series (all groups)" if compared_only
                else "C1 z-score over compared groups only")
    c1 = pd.concat([fixed_component_glm(c, fixed) for c in alternative]).assign(analysis=c1_label)
    pooled_std, cohort_dummies = standardised_pool([*original_validation, *new], "extended_validation_pooled")
    c2 = glm_significance(pooled_std.scores, pooled_std.labels, fixed, covariates=cohort_dummies).assign(
        dataset_id=pooled_std.dataset_id, analysis="C2 per-cohort standardised scores + cohort fixed effects")
    original_std, original_dummies = standardised_pool(original_validation, "original_validation_pooled")
    c2_original = glm_significance(original_std.scores, original_std.labels, fixed,
                                   covariates=original_dummies).assign(
        dataset_id=original_std.dataset_id, analysis="C2 per-cohort standardised scores + cohort fixed effects")
    c3 = []
    for cohort in new:
        covariates = pd.DataFrame({"age": cohort.metadata["age"].astype(float)}, index=cohort.scores.index)
        # Sex is not recorded in the GEO record of GSE167186; adjust for it only when available.
        sex_known = cohort.metadata["sex"].notna().all()
        if sex_known:
            covariates["male"] = (cohort.metadata["sex"] == "male").astype(float).values
        label = "C3 adjusted for age and sex" if sex_known else "C3 adjusted for age (sex not recorded)"
        c3.append(glm_significance(cohort.scores, cohort.labels, fixed, covariates=covariates).assign(
            dataset_id=cohort.dataset_id, analysis=label))
    sensitivity = pd.concat([c1, c2_original, c2, *c3])
    say(sensitivity[["dataset_id", "analysis", "coef", "p_value"]].round(4).to_string())

    summary = pd.DataFrame([cohort_summary(c) for c in new])
    outputs = {
        "cohort_summary": summary,
        "b1_new_cohorts_fixed_glm": b1_glm,
        "b1_new_cohorts_component_tests": b1_tests,
        "b1_new_cohorts_transfer_auc": b1_transfer,
        "b2_new_cohorts_lasso_frequency": b2_frequency,
        "b2_new_cohorts_selected_glm": b2_glm,
        "b2_new_cohorts_nested_cv": b2_nested,
        "b3_extended_validation_fixed_glm": b3_glm,
        "b3_extended_validation_component_tests": b3_tests,
        "b3_extended_validation_transfer_auc": b3_transfer,
        "b3_sign_concordance": concordance,
        "b4_pooled_discovery_lasso_frequency": b4_frequency,
        "b4_pooled_discovery_glm": b4_glm,
        "b4_pooled_discovery_nested_cv": b4_nested,
        "validation_power": power,
    }
    for name, table in outputs.items():
        round_frame(table).to_csv(out / f"{name}.csv", index=not isinstance(table.index, pd.RangeIndex))
    round_frame(sensitivity).to_csv(sensitivity_dir / "sensitivity_fixed_glm.csv")
    scores = pd.concat([c.scores.assign(label=c.labels, dataset_id=c.dataset_id, comparison=c.comparison)
                        for c in new])
    round_frame(scores).to_csv(out / "projected_scores.csv")
    n_concordant = int(concordance["concordant"].sum())
    write_run_metadata(out, {"experiment": "B (extension)",
                             "new_datasets": [c.dataset_id for c in new],
                             "sign_concordance": f"{n_concordant}/{len(concordance)}",
                             "sign_test_p_one_sided": sign_test(n_concordant, len(concordance))})
    say(f"\nExperiment B outputs written to {out}")
    return outputs

