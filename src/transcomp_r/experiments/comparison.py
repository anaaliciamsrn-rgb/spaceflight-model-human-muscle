"""Machine-readable comparison of Experiment A (original data) and
Experiment B (original data + two new cohorts).

Reads the CSV outputs of both experiments (never recomputes anything) and
writes results/comparison/comparison_table.csv with the columns
Metric | Original | Extended | Difference | Note.

"Difference" is Extended - Original for numeric metrics and empty otherwise.
Metrics that cannot change by construction (the mouse PCA is fitted on mouse
data only) are reported with the note "unchanged by design".
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from transcomp_r.utils.config import load_analysis_config
from transcomp_r.utils.paths import COMPARISON_DIR, EXTENSION_DIR, REPLICATION_DIR, TABLES_DIR, ensure_dir


def _read(directory: Path, name: str, index: bool = True) -> pd.DataFrame:
    """Read a saved result table, failing with a hint if the experiment has not been run yet."""
    path = directory / f"{name}.csv"
    if not path.exists():
        raise FileNotFoundError(f"{path} is missing; run the corresponding experiment first.")
    return pd.read_csv(path, index_col=0 if index else None)


def _row(metric: str, original: object, extended: object, note: str = "") -> dict[str, object]:
    """One row of the A-vs-B table; the difference is computed only when both values are numeric."""
    numeric = isinstance(original, (int, float)) and isinstance(extended, (int, float))
    difference = extended - original if numeric else ""
    return {"Metric": metric, "Original": original, "Extended": extended,
            "Difference": difference, "Note": note}


def build_comparison_table() -> pd.DataFrame:
    """Assemble the A-vs-B table from saved results."""
    fixed = load_analysis_config()["extension"]["fixed_pcs"]

    a_summary = _read(REPLICATION_DIR, "cohort_summary", index=False)
    b_summary = _read(EXTENSION_DIR, "cohort_summary", index=False)
    b_primary = b_summary[b_summary["role"] == "extension"]
    rederivation = _read(REPLICATION_DIR, "mouse_pca_rederivation")
    a_lasso = _read(REPLICATION_DIR, "discovery_lasso_frequency")
    a_glm = _read(REPLICATION_DIR, "discovery_glm")
    a_fixed = _read(REPLICATION_DIR, "fixed_component_glm")
    a_tests = _read(REPLICATION_DIR, "component_tests")
    a_transfer = _read(REPLICATION_DIR, "transfer_auc", index=False)
    a_nested = _read(REPLICATION_DIR, "nested_cv", index=False)
    b3_glm = _read(EXTENSION_DIR, "b3_extended_validation_fixed_glm")
    b3_tests = _read(EXTENSION_DIR, "b3_extended_validation_component_tests")
    b3_transfer = _read(EXTENSION_DIR, "b3_extended_validation_transfer_auc", index=False)
    concordance = _read(EXTENSION_DIR, "b3_sign_concordance", index=False)
    b4_lasso = _read(EXTENSION_DIR, "b4_pooled_discovery_lasso_frequency")
    b4_glm = _read(EXTENSION_DIR, "b4_pooled_discovery_glm")
    b4_nested = _read(EXTENSION_DIR, "b4_pooled_discovery_nested_cv", index=False)
    power = _read(EXTENSION_DIR, "validation_power")

    original_pool = "original_validation_pooled"
    a_val_glm = a_fixed[a_fixed["dataset_id"] == original_pool]
    a_val_tests = a_tests[a_tests["dataset_id"] == original_pool]
    a_val_transfer = a_transfer[a_transfer["test"] == original_pool].iloc[0]
    b_transfer = b3_transfer.iloc[0]

    n_case_a, n_control_a = int(a_summary["n_case"].sum()), int(a_summary["n_control"].sum())
    n_case_b = n_case_a + int(b_primary["n_case"].sum())
    n_control_b = n_control_a + int(b_primary["n_control"].sum())
    original_ids = set(a_summary["dataset_id"])
    concordance_a = concordance[concordance["dataset_id"].isin(original_ids)]

    rows = [
        _row("Human cohorts analysed", len(a_summary), len(a_summary) + len(b_primary)),
        _row("Human subjects analysed (primary comparisons)", n_case_a + n_control_a, n_case_b + n_control_b),
        _row("Sarcopenia cases analysed", n_case_a, n_case_b),
        _row("Controls analysed", n_control_a, n_control_b),
        _row("Independent validation subjects", int(a_val_glm["n_case"].iloc[0] + a_val_glm["n_control"].iloc[0]),
             int(b3_glm["n_case"].iloc[0] + b3_glm["n_control"].iloc[0]),
             "validation = all cohorts except the discovery cohort GSE111016"),
        _row("Independent validation cases", int(a_val_glm["n_case"].iloc[0]), int(b3_glm["n_case"].iloc[0])),
        _row("Mouse PCs retained (80% variance)", len(rederivation), len(rederivation),
             "unchanged by design: the PCA is fitted on mouse data only"),
        _row("Cumulative mouse variance explained by retained PCs",
             float(rederivation["cumulative_explained_variance"].iloc[-1]),
             float(rederivation["cumulative_explained_variance"].iloc[-1]), "unchanged by design"),
        _row("Components selected by the discovery procedure (LASSO, >=10/20 repeats)",
             "+".join(a_lasso.index[a_lasso["selected"]]) or "none",
             "+".join(b4_lasso.index[b4_lasso["selected"]]) or "none",
             "Original = GSE111016 only; Extended = all five cohorts pooled (B4)"),
    ]
    for pc in fixed:
        rows.append(_row(
            f"Discovery-procedure GLM p-value, {pc}",
            float(a_glm.loc[pc, "p_value"]) if pc in a_glm.index else "not selected",
            float(b4_glm.loc[pc, "p_value"]) if pc in b4_glm.index else "not selected",
            "selection and test on the same samples (selective inference)"))
    for pc in fixed:
        rows.append(_row(f"Validation GLM coefficient, {pc} (fixed {'+'.join(fixed)})",
                         float(a_val_glm.loc[pc, "coef"]), float(b3_glm.loc[pc, "coef"]),
                         "per unit of projected score"))
        rows.append(_row(f"Validation GLM p-value, {pc}", float(a_val_glm.loc[pc, "p_value"]),
                         float(b3_glm.loc[pc, "p_value"]), "Wald test, no re-selection"))
        rows.append(_row(f"Validation Hedges' g (SA - C), {pc}", float(a_val_tests.loc[pc, "hedges_g"]),
                         float(b3_tests.loc[pc, "hedges_g"]), "univariate effect size"))
        rows.append(_row(f"Validation Mann-Whitney p-value, {pc}", float(a_val_tests.loc[pc, "mannwhitney_p"]),
                         float(b3_tests.loc[pc, "mannwhitney_p"])))
        rows.append(_row(f"Power to detect the discovery effect size, {pc}",
                         float(power.loc[pc, "power_original_validation"]),
                         float(power.loc[pc, "power_extended_validation"]),
                         f"two-sample t-test, alpha 0.05, d = {power.loc[pc, 'discovery_hedges_g']:.2f}"))
    rows += [
        _row("Sign concordance with discovery (cohort x component)",
             f"{int(concordance_a['concordant'].sum())}/{len(concordance_a)}",
             f"{int(concordance['concordant'].sum())}/{len(concordance)}",
             "sign of each cohort's fixed-component GLM coefficient"),
        _row("Transfer AUC (discovery model -> pooled validation)", float(a_val_transfer["auc"]),
             float(b_transfer["auc"]),
             f"95% bootstrap CI original [{a_val_transfer['auc_ci_low']:.3f}, {a_val_transfer['auc_ci_high']:.3f}], "
             f"extended [{b_transfer['auc_ci_low']:.3f}, {b_transfer['auc_ci_high']:.3f}]"),
        _row("Transfer AUC p-value (Mann-Whitney)", float(a_val_transfer["auc_p_mannwhitney"]),
             float(b_transfer["auc_p_mannwhitney"])),
        _row("Nested cross-validated AUC of the discovery procedure", float(a_nested["auc_nested"].iloc[0]),
             float(b4_nested["auc_nested"].iloc[0]),
             "Original = GSE111016 only; Extended = all five cohorts pooled"),
        _row("Naive (same-data) AUC of the discovery procedure", float(a_nested["auc_naive"].iloc[0]),
             float(b4_nested["auc_naive"].iloc[0])),
    ]
    table = pd.DataFrame(rows)
    for column in ("Original", "Extended", "Difference"):
        table[column] = table[column].map(lambda v: round(v, 6) if isinstance(v, float) else v)
    return table


def run(verbose: bool = True) -> pd.DataFrame:
    """Write the comparison table as CSV (machine-readable) and Markdown."""
    table = build_comparison_table()
    ensure_dir(COMPARISON_DIR)
    ensure_dir(TABLES_DIR)
    table.to_csv(COMPARISON_DIR / "comparison_table.csv", index=False)
    table.to_csv(TABLES_DIR / "comparison_table.csv", index=False)

    def fmt(value: object) -> str:
        """Format floats with four significant digits and everything else as text."""
        return f"{value:.4g}" if isinstance(value, float) else str(value)

    lines = ["| Metric | Original | Extended | Difference | Note |", "|---|---|---|---|---|"]
    lines += [f"| {r.Metric} | {fmt(r.Original)} | {fmt(r.Extended)} | {fmt(r.Difference)} | {r.Note} |"
              for r in table.itertuples()]
    (COMPARISON_DIR / "comparison_table.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    if verbose:
        print(table.to_string(index=False))
    return table
