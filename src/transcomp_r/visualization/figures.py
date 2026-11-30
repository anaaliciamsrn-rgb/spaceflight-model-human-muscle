"""Publication figures for Experiments A and B.

Figures are drawn from the saved CSV results (results/replication/,
results/extension/), so they always show exactly the numbers in the tables.
Colours follow the Okabe-Ito colour-blind-safe palette. Captions state the
statistical test; a visual separation in a scatter plot is never presented as
evidence on its own.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")  # file output only; no display needed

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import roc_curve

from transcomp_r.analysis.statistics import transfer_scores
from transcomp_r.data.human import CASE
from transcomp_r.utils.config import load_analysis_config
from transcomp_r.utils.paths import EXTENSION_DIR, FIGURES_DIR, HETEROGENEITY_DIR, REPLICATION_DIR, ensure_dir

CASE_COLOUR = "#D55E00"      # vermillion
CONTROL_COLOUR = "#0072B2"   # blue
ORIGINAL_COLOUR = "#0072B2"
NEW_COLOUR = "#E69F00"       # orange
POOLED_COLOUR = "#000000"
DPI = 300

plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
                     "legend.fontsize": 8, "figure.dpi": 100})

COHORT_NAMES = {
    "GSE111016": "GSE111016 (discovery, original)",
    "GSE111006": "GSE111006 (validation, original)",
    "GSE111010": "GSE111010 (validation, original)",
    "GSE226151": "GSE226151 (new dataset 1)",
    "GSE167186": "GSE167186 (new dataset 2)",
    "original_validation_pooled": "Pooled validation, original (A)",
    "extended_validation_pooled": "Pooled validation, extended (B)",
}


def _save(figure: plt.Figure, name: str) -> None:
    """Save a figure under results/figures and close it."""
    ensure_dir(FIGURES_DIR)
    figure.savefig(FIGURES_DIR / f"{name}.png", dpi=DPI, bbox_inches="tight")
    plt.close(figure)
    print(f"  [figure] results/figures/{name}.png")


def plot_replication() -> None:
    """Figure 1: discovery-cohort scores on the paper's three components."""
    scores = pd.read_csv(REPLICATION_DIR / "projected_scores.csv", index_col=0)
    glm = pd.read_csv(REPLICATION_DIR / "discovery_glm.csv", index_col=0)
    discovery = scores[scores["dataset_id"] == "GSE111016"]
    pairs = [("PC3", "PC4"), ("PC3", "PC6"), ("PC4", "PC6")]
    figure, axes = plt.subplots(1, 3, figsize=(10, 3.4))
    for axis, (x, y) in zip(axes, pairs):
        for label, colour, name in ((CASE, CASE_COLOUR, "Sarcopenia"), ("C", CONTROL_COLOUR, "Control")):
            subset = discovery[discovery["label"] == label]
            axis.scatter(subset[x], subset[y], s=22, color=colour, edgecolor="white", linewidth=0.5,
                         label=f"{name} (n={len(subset)})")
        axis.axhline(0, color="0.7", linewidth=0.6)
        axis.axvline(0, color="0.7", linewidth=0.6)
        axis.set_xlabel(f"{x} score (GLM p = {glm.loc[x, 'p_value']:.4f})")
        axis.set_ylabel(f"{y} score (GLM p = {glm.loc[y, 'p_value']:.4f})")
    axes[0].legend(frameon=False, loc="best")
    figure.suptitle("Experiment A: GSE111016 projected onto the published mouse components\n"
                    "p-values: logistic GLM on LASSO-selected PC2+PC3+PC4+PC6 (same samples used for "
                    "selection); scatter is descriptive only", fontsize=9)
    figure.tight_layout()
    _save(figure, "fig1_replication_discovery_projection")


def _forest_rows() -> pd.DataFrame:
    """Stack the per-cohort component tests of experiments A and B for the forest plot."""
    a_tests = pd.read_csv(REPLICATION_DIR / "component_tests.csv", index_col=0)
    b1 = pd.read_csv(EXTENSION_DIR / "b1_new_cohorts_component_tests.csv", index_col=0)
    b3 = pd.read_csv(EXTENSION_DIR / "b3_extended_validation_component_tests.csv", index_col=0)
    return pd.concat([a_tests, b1, b3]).reset_index()


def plot_effect_sizes() -> None:
    """Figure 2: Hedges' g (sarcopenia - control) per cohort and component."""
    fixed = load_analysis_config()["extension"]["fixed_pcs"]
    rows = _forest_rows()
    order = list(COHORT_NAMES)
    figure, axes = plt.subplots(1, len(fixed), figsize=(11, 3.8), sharey=True)
    for axis, component in zip(axes, fixed):
        data = rows[rows["component"] == component].set_index("dataset_id").reindex(order).dropna(how="all")
        positions = np.arange(len(data))[::-1]
        for position, (dataset_id, row) in zip(positions, data.iterrows()):
            colour = (POOLED_COLOUR if "pooled" in dataset_id
                      else NEW_COLOUR if dataset_id in ("GSE226151", "GSE167186") else ORIGINAL_COLOUR)
            marker = "D" if "pooled" in dataset_id else "o"
            axis.errorbar(row["hedges_g"], position,
                          xerr=[[row["hedges_g"] - row["hedges_g_ci_low"]], [row["hedges_g_ci_high"] - row["hedges_g"]]],
                          fmt=marker, color=colour, capsize=2, markersize=5, linewidth=1)
            axis.text(1.02, position, f"{int(row['n_case'])}/{int(row['n_control'])}",
                      transform=axis.get_yaxis_transform(), fontsize=7, va="center")
        axis.axvline(0, color="0.5", linewidth=0.8, linestyle="--")
        axis.set_yticks(positions)
        axis.set_yticklabels([COHORT_NAMES[d] for d in data.index])
        axis.set_xlabel("Hedges' g (sarcopenia - control), 95% CI")
        axis.set_title(component)
    figure.suptitle("Per-cohort effect sizes of the paper's components (right margin: n cases / n controls)",
                    fontsize=9)
    figure.tight_layout()
    _save(figure, "fig2_effect_sizes_by_cohort")


def plot_transfer_roc() -> None:
    """Figure 3: ROC of the discovery-cohort model applied to each validation set."""
    fixed = load_analysis_config()["extension"]["fixed_pcs"]
    a_scores = pd.read_csv(REPLICATION_DIR / "projected_scores.csv", index_col=0)
    b_scores = pd.read_csv(EXTENSION_DIR / "projected_scores.csv", index_col=0)
    b_primary = b_scores
    discovery = a_scores[a_scores["dataset_id"] == "GSE111016"]
    original = a_scores[a_scores["dataset_id"] != "GSE111016"]
    extended = pd.concat([original, b_primary.drop(columns="comparison")])
    a_auc = pd.read_csv(REPLICATION_DIR / "transfer_auc.csv").set_index("test")
    b_auc = pd.read_csv(EXTENSION_DIR / "b3_extended_validation_transfer_auc.csv").iloc[0]

    figure, axis = plt.subplots(figsize=(4.2, 4))
    for frame, colour, label in (
        (original, ORIGINAL_COLOUR,
         f"Original validation (A), AUC {a_auc.loc['original_validation_pooled', 'auc']:.3f} "
         f"[{a_auc.loc['original_validation_pooled', 'auc_ci_low']:.3f}, "
         f"{a_auc.loc['original_validation_pooled', 'auc_ci_high']:.3f}]"),
        (extended, NEW_COLOUR,
         f"Extended validation (B), AUC {b_auc['auc']:.3f} [{b_auc['auc_ci_low']:.3f}, {b_auc['auc_ci_high']:.3f}]"),
    ):
        probabilities = transfer_scores(discovery[fixed], discovery["label"], frame[fixed], fixed)
        fpr, tpr, _ = roc_curve((frame["label"] == CASE).astype(int), probabilities)
        axis.plot(fpr, tpr, color=colour, linewidth=1.5, label=f"{label}\n(n={len(frame)})")
    axis.plot([0, 1], [0, 1], color="0.6", linestyle="--", linewidth=0.8)
    axis.set_xlabel("False positive rate")
    axis.set_ylabel("True positive rate")
    axis.set_title("Discovery model (GSE111016, PC3+PC4+PC6)\napplied unchanged to validation cohorts")
    axis.legend(frameon=False, loc="lower right", fontsize=6.5)
    figure.tight_layout()
    _save(figure, "fig3_transfer_roc")


def plot_comparison() -> None:
    """Figure 4: validation p-values and power, original vs extended."""
    fixed = load_analysis_config()["extension"]["fixed_pcs"]
    a_glm = pd.read_csv(REPLICATION_DIR / "fixed_component_glm.csv", index_col=0)
    a_glm = a_glm[a_glm["dataset_id"] == "original_validation_pooled"]
    b_glm = pd.read_csv(EXTENSION_DIR / "b3_extended_validation_fixed_glm.csv", index_col=0)
    power = pd.read_csv(EXTENSION_DIR / "validation_power.csv", index_col=0)
    x = np.arange(len(fixed))
    width = 0.38
    figure, (left, right) = plt.subplots(1, 2, figsize=(8, 3.2))
    left.bar(x - width / 2, -np.log10(a_glm.loc[fixed, "p_value"]), width, color=ORIGINAL_COLOUR,
             label=f"Original validation (n={int(a_glm['n_case'].iloc[0] + a_glm['n_control'].iloc[0])})")
    left.bar(x + width / 2, -np.log10(b_glm.loc[fixed, "p_value"]), width, color=NEW_COLOUR,
             label=f"Extended validation (n={int(b_glm['n_case'].iloc[0] + b_glm['n_control'].iloc[0])})")
    left.axhline(-np.log10(0.05), color="0.3", linestyle="--", linewidth=0.8)
    left.text(len(fixed) - 0.5, -np.log10(0.05), "p = 0.05", fontsize=7, va="bottom", ha="right")
    left.set_xticks(x, fixed)
    left.set_ylabel("-log10 p (Wald, fixed PC3+PC4+PC6 GLM)")
    left.set_title("Validation test, no re-selection")
    left.legend(frameon=False, fontsize=7)
    right.bar(x - width / 2, power.loc[fixed, "power_original_validation"], width, color=ORIGINAL_COLOUR,
              label="Original validation")
    right.bar(x + width / 2, power.loc[fixed, "power_extended_validation"], width, color=NEW_COLOUR,
              label="Extended validation")
    right.axhline(0.8, color="0.3", linestyle="--", linewidth=0.8)
    right.set_ylim(0, 1)
    right.set_xticks(x, fixed)
    right.set_ylabel("Power (two-sample t, alpha 0.05)")
    right.set_title("Power to detect the discovery effect size")
    right.legend(frameon=False, fontsize=7)
    figure.tight_layout()
    _save(figure, "fig4_original_vs_extended")


def plot_new_cohorts() -> None:
    """Figure 5: component scores in the two new cohorts, sarcopenia vs healthy controls."""
    fixed = load_analysis_config()["extension"]["fixed_pcs"]
    scores = pd.read_csv(EXTENSION_DIR / "projected_scores.csv", index_col=0)
    split = scores["comparison"].str.split(" vs ", expand=True)
    scores["group"] = np.where(scores["label"] == CASE, split[0], split[1])
    scores = scores[~scores.index.duplicated()]
    orders = {"GSE226151": ["healthy aged", "sarcopenia"],
              "GSE167186": ["Old Healthy", "Sarcopenia"]}
    figure, axes = plt.subplots(2, len(fixed), figsize=(8, 5.4))
    rng = np.random.default_rng(0)  # horizontal jitter only
    for row, (dataset_id, groups) in enumerate(orders.items()):
        subset = scores[scores["dataset_id"] == dataset_id]
        for column, component in enumerate(fixed):
            axis = axes[row, column]
            values = [subset.loc[subset["group"] == g, component].values for g in groups]
            axis.boxplot(values, widths=0.5, showfliers=False)
            for position, data in enumerate(values, start=1):
                axis.scatter(position + rng.uniform(-0.12, 0.12, len(data)), data, s=8, alpha=0.7,
                             color=CASE_COLOUR if "arcopenia" in groups[position - 1] else CONTROL_COLOUR)
            axis.set_xticks(range(1, len(groups) + 1), [f"{g}\n(n={len(v)})" for g, v in zip(groups, values)],
                            fontsize=7)
            axis.set_title(f"{dataset_id}: {component}")
            axis.set_ylabel("Projected score")
    figure.suptitle("New cohorts: scores on the paper's components by group (descriptive; tests in "
                    "b1_new_cohorts_*.csv)", fontsize=9)
    figure.tight_layout()
    _save(figure, "fig5_new_cohorts_by_group")


def plot_extension() -> None:
    """All figures that need Experiment B outputs."""
    plot_effect_sizes()
    plot_transfer_roc()
    plot_comparison()
    plot_new_cohorts()


def plot_heterogeneity() -> None:
    """Figures 6-7: cross-cohort meta-analysis and component selection by cohort."""
    meta = pd.read_csv(HETEROGENEITY_DIR / "h1_meta_analysis.csv")
    figure, axis = plt.subplots(figsize=(6.5, 4.2))
    sets = [("all five cohorts", ORIGINAL_COLOUR, -0.15), ("four independent cohorts", NEW_COLOUR, 0.15)]
    components = list(dict.fromkeys(meta["component"]))
    positions = np.arange(len(components))[::-1]
    for label, colour, offset in sets:
        data = meta[meta["cohort_set"] == label].set_index("component").loc[components]
        axis.errorbar(data["pooled_hedges_g"], positions + offset,
                      xerr=[data["pooled_hedges_g"] - data["ci_low"], data["ci_high"] - data["pooled_hedges_g"]],
                      fmt="o", color=colour, capsize=2, markersize=4, label=label.capitalize())
        for position, (_, row) in zip(positions, data.iterrows()):
            axis.text(1.01, position + offset, f"I²={row['i_squared'] * 100:.0f}%  p={row['p_value']:.2g}",
                      transform=axis.get_yaxis_transform(), fontsize=6.5, va="center", color=colour)
    axis.axvline(0, color="0.5", linestyle="--", linewidth=0.8)
    axis.set_yticks(positions, components)
    axis.set_xlabel("Pooled Hedges' g (sarcopenia - control), random effects, 95% CI")
    axis.set_title("Is any mouse component consistently associated with sarcopenia?", fontsize=9)
    axis.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, fontsize=7)
    figure.tight_layout()
    _save(figure, "fig6_meta_analysis_by_component")

    stability = pd.read_csv(HETEROGENEITY_DIR / "h3_selection_stability.csv")
    matrix = stability.pivot(index="dataset_id", columns="component", values="selection_probability")
    cross = pd.read_csv(HETEROGENEITY_DIR / "h4_cross_cohort_generalisation.csv")
    auc = cross.pivot(index="selected_in", columns="tested_in", values="auc")
    figure, (left, right) = plt.subplots(1, 2, figsize=(11, 3.6), gridspec_kw={"width_ratios": [1.3, 1]})
    image = left.imshow(matrix.values, cmap="Blues", vmin=0, vmax=1, aspect="auto")
    left.set_xticks(range(matrix.shape[1]), matrix.columns)
    left.set_yticks(range(matrix.shape[0]), matrix.index)
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            value = matrix.values[i, j]
            left.text(j, i, f"{value:.2f}", ha="center", va="center", fontsize=7,
                      color="white" if value > 0.6 else "black")
    left.set_title("Selection probability (80% subsamples)", fontsize=9)
    figure.colorbar(image, ax=left, fraction=0.04)
    image = right.imshow(auc.values, cmap="RdBu_r", vmin=0.2, vmax=0.8, aspect="auto")
    right.set_xticks(range(auc.shape[1]), auc.columns, rotation=30, ha="right")
    right.set_yticks(range(auc.shape[0]), auc.index)
    for i in range(auc.shape[0]):
        for j in range(auc.shape[1]):
            if np.isfinite(auc.values[i, j]):
                right.text(j, i, f"{auc.values[i, j]:.2f}", ha="center", va="center", fontsize=7)
    right.set_xlabel("Tested in")
    right.set_ylabel("Components selected in")
    right.set_title("Cross-cohort AUC (0.5 = chance)", fontsize=9)
    figure.colorbar(image, ax=right, fraction=0.04)
    figure.tight_layout()
    _save(figure, "fig7_selection_by_cohort")
