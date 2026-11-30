"""Experiment A -- replication of Ball et al. (2026) on the paper's own data.

Steps
-----
A1  Mouse PCA re-derivation check. OSD-103 counts are preprocessed, mapped
    to human orthologs and decomposed with both PCA conventions; each set of
    loadings is correlated with the published Q_mouse. (Paper step, re-run.)
A2  Discovery analysis (paper Fig. 2). GSE111016 is projected onto the
    PUBLISHED Q_mouse; repeated LASSO selects components; a logistic GLM on
    the selected components gives the p-values compared with the paper.
A3  Validation with the original validation cohorts (GSE111006, GSE111010).
    The paper validated with gene-level PLS-DA, which is NOT replicated here.
    Instead the paper's three significant components (PC3, PC4, PC6) are
    tested with the same GLM, without re-selection, per cohort and pooled.
    This is an additional test on the original data, labelled as such.
A4  Selective-inference audit: nested cross-validated AUC vs the naive
    same-data AUC in the discovery cohort.

Outputs are written to results/replication/ and are the "Original" column of
the A-vs-B comparison table.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from transcomp_r.analysis.nested_cv import nested_cv_auc
from transcomp_r.analysis.selection import glm_significance, lasso_logistic_selection
from transcomp_r.analysis.transcomp import (
    fit_reference_pca_authors_convention,
    fit_reference_pca_methods_convention,
    load_published_mouse_loadings,
    loading_correlations,
)
from transcomp_r.data.mouse import build_mouse_matrix_in_human_symbols
from transcomp_r.data.registry import datasets_for_experiment
from transcomp_r.experiments.common import (
    ProjectedCohort,
    cohort_summary,
    component_tests,
    fixed_component_glm,
    pool,
    project_cohort,
    round_frame,
    transfer_auc,
    write_run_metadata,
)
from transcomp_r.utils.config import load_analysis_config
from transcomp_r.utils.paths import REPLICATION_DIR, ensure_dir

DISCOVERY_ID = "GSE111016"


def mouse_pca_rederivation() -> pd.DataFrame:
    """A1: correlate re-derived mouse loadings with the published Q_mouse."""
    variance_target = load_analysis_config()["mouse_pca"]["variance_target"]
    published = load_published_mouse_loadings()
    mouse, _ = build_mouse_matrix_in_human_symbols()
    authors_q, authors_var, authors_n = fit_reference_pca_authors_convention(mouse, variance_target)
    methods_q, _, methods_n = fit_reference_pca_methods_convention(mouse, variance_target)
    table = pd.DataFrame({
        "abs_r_authors_code_convention": loading_correlations(authors_q, published),
        "abs_r_methods_text_convention": loading_correlations(methods_q, published),
        "explained_variance_ratio": pd.Series(authors_var[:len(published.columns)], index=published.columns),
    })
    table["cumulative_explained_variance"] = table["explained_variance_ratio"].cumsum()
    table.index.name = "component"
    table.attrs.update({
        "n_pcs_authors_convention": authors_n, "n_pcs_methods_convention": methods_n,
        "genes_mouse_matrix": mouse.shape[1],
        "genes_shared_with_published": int(len(authors_q.index.intersection(published.index))),
    })
    return table


def discovery_analysis(q_mouse: pd.DataFrame) -> tuple[ProjectedCohort, pd.DataFrame, pd.DataFrame]:
    """A2: LASSO selection + GLM in the discovery cohort, as in the paper."""
    config = load_analysis_config()
    lasso = config["lasso_selection"]
    cohort = project_cohort(DISCOVERY_ID, q_mouse)
    selection = lasso_logistic_selection(
        cohort.scores, cohort.labels,
        n_repeats=lasso["n_repeats"], n_folds=lasso["n_folds"], seed=lasso["seed"],
        c_grid=np.logspace(*lasso["c_grid_log10"]),
        selection_fraction=lasso["selection_fraction"],
    )
    frequency = selection.frequency.to_frame("nonzero_in_repeats")
    frequency["n_repeats"] = selection.n_repeats
    frequency["selected"] = frequency.index.isin(selection.selected_pcs)
    frequency.index.name = "component"

    glm = glm_significance(cohort.scores, cohort.labels, selection.selected_pcs,
                           alpha=config["glm"]["alpha"])
    paper = config["paper_reported"]["p_values"]
    glm["paper_p_value"] = [paper.get(pc, np.nan) for pc in glm.index]
    glm["abs_difference_from_paper"] = (glm["p_value"] - glm["paper_p_value"]).abs()
    return cohort, frequency, glm


def run(verbose: bool = True) -> dict[str, pd.DataFrame]:
    """Run Experiment A and write every output to results/replication/."""
    out = ensure_dir(REPLICATION_DIR)
    config = load_analysis_config()
    fixed = config["extension"]["fixed_pcs"]
    seed = config["extension"]["bootstrap_seed"]
    say = print if verbose else (lambda *args, **kwargs: None)

    say("A1  Re-deriving the mouse PCA from OSD-103 counts")
    rederivation = mouse_pca_rederivation()
    say(rederivation.round(3).to_string())
    say(f"    PCs retained (80% variance): authors' convention = {rederivation.attrs['n_pcs_authors_convention']}")

    q_mouse = load_published_mouse_loadings()
    say(f"\nA2  Discovery cohort {DISCOVERY_ID} projected onto published Q_mouse "
        f"({q_mouse.shape[0]} genes x {q_mouse.shape[1]} PCs)")
    discovery, frequency, discovery_glm = discovery_analysis(q_mouse)
    say(frequency.to_string())
    say(discovery_glm[["coef", "p_value", "paper_p_value", "n_case", "n_control"]].to_string())

    say("\nA3  Original validation cohorts, fixed components " + "+".join(fixed))
    validation_ids = [r.dataset_id for r in datasets_for_experiment("A", role="validation")]
    validation = [project_cohort(dataset_id, q_mouse) for dataset_id in validation_ids]
    pooled_validation = pool(validation, "original_validation_pooled")
    cohorts = [discovery, *validation, pooled_validation]
    fixed_glm = pd.concat([fixed_component_glm(c, fixed) for c in cohorts])
    tests = pd.concat([component_tests(c) for c in cohorts])
    transfer = pd.DataFrame([transfer_auc(discovery, c, fixed, seed) for c in [*validation, pooled_validation]])
    say(fixed_glm[["dataset_id", "coef", "p_value", "n_case", "n_control"]].round(4).to_string())
    say(transfer[["test", "auc", "auc_ci_low", "auc_ci_high", "n_case", "n_control"]].round(3).to_string())

    say("\nA4  Nested cross-validation in the discovery cohort")
    nested_config = config["extension"]["nested_cv"]
    nested = nested_cv_auc(discovery.scores, discovery.labels, n_outer_folds=nested_config["n_outer_folds"],
                           n_repeats=nested_config["n_repeats"], lasso_repeats=nested_config["lasso_repeats"],
                           seed=nested_config["seed"])
    nested_table = pd.DataFrame([{
        "dataset_id": DISCOVERY_ID, "auc_nested": nested.auc_nested, "auc_naive": nested.auc_naive,
        "optimism": nested.optimism, "n_outer_folds_scored": len(nested.auc_per_fold),
        **{f"selection_stability_{pc}": value for pc, value in nested.selection_stability.items()},
    }])
    say(nested_table[["auc_nested", "auc_naive", "optimism"]].round(3).to_string(index=False))

    summary = pd.DataFrame([cohort_summary(c) for c in [discovery, *validation]])
    outputs = {
        "mouse_pca_rederivation": rederivation,
        "discovery_lasso_frequency": frequency,
        "discovery_glm": discovery_glm,
        "fixed_component_glm": fixed_glm,
        "component_tests": tests,
        "transfer_auc": transfer,
        "nested_cv": nested_table,
        "cohort_summary": summary,
    }
    for name, table in outputs.items():
        round_frame(table).to_csv(out / f"{name}.csv", index=not isinstance(table.index, pd.RangeIndex))
    scores = pd.concat([c.scores.assign(label=c.labels, dataset_id=c.dataset_id) for c in [discovery, *validation]])
    round_frame(scores).to_csv(out / "projected_scores.csv")
    write_run_metadata(out, {"experiment": "A (replication)", **rederivation.attrs})
    say(f"\nExperiment A outputs written to {out}")
    return outputs
