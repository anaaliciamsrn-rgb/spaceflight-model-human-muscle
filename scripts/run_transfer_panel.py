"""Transfer panel: the paper's fixed model applied to many vastus lateralis cohorts.

EXPLORATORY. The discovery model of Ball et al. (logistic model on the
published mouse components PC3 + PC4 + PC6, fitted on GSE111016 only) is applied
UNCHANGED to every human vastus lateralis cohort prepared under
data/raw/transfer_panel/<ID>/ (see scripts/transfer_panel/), plus the cohorts
already analysed in this repository. Nothing is refitted on the evaluation
cohorts.

For each cohort (and, where both sexes are present, for men and women
separately):
  - gene coverage of the published Q_mouse;
  - transfer AUC with 2,000-resample stratified bootstrap 95 % CI, and a
    Mann-Whitney p-value (BH-adjusted across all rows of the panel);
  - Hedges' g (case - control) with 95 % CI for PC3, PC4, PC6;
  - fixed PC3+PC4+PC6 GLM coefficient signs and p-values;
  - number of GLM signs matching the discovery direction (+, +, -).

"case" is always the more impaired / older / disused / diseased state, fixed by
the preparation rules before any expression data were examined.

Preprocessing is the repository pipeline: RNA-seq counts -> >=10 reads in >=2
samples, log2(x+1), per-gene z-score within cohort; microarrays (already log2)
-> per-gene z-score within cohort. The z-score is computed over the selected
samples of each cohort (transductive, batch-level transfer).

Outputs: results/transfer_panel/ (tables CSV + Markdown) and
results/figures/fig8_transfer_panel.png
Run:     python scripts/run_transfer_panel.py
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from transcomp_r.analysis.selection import glm_significance
from transcomp_r.analysis.statistics import bootstrap_auc_ci, per_component_tests, transfer_scores
from transcomp_r.analysis.transcomp import load_published_mouse_loadings
from transcomp_r.data.human import load_cohort
from transcomp_r.data.preprocessing import filter_log_zscore_genes_by_samples, zscore_genes_by_samples
from transcomp_r.utils.paths import EXTENSION_DIR, FIGURES_DIR, PROJECT_ROOT, RAW_DIR, REPLICATION_DIR, ensure_dir

warnings.filterwarnings("ignore")
PANEL_DIR = RAW_DIR / "transfer_panel"
OUT = PROJECT_ROOT / "results" / "transfer_panel"
PCS = ["PC3", "PC4", "PC6"]
DISCOVERY_SIGNS = {"PC3": 1, "PC4": 1, "PC6": -1}
MIN_PER_GROUP = 4
SEED = 2026
CATEGORY_ORDER = ["sarcopenia", "frailty", "ageing", "disuse", "immobilization",
                  "cachexia", "disease_weakness", "exercise_training"]


def project(expression: pd.DataFrame, q: pd.DataFrame) -> tuple[pd.DataFrame, int]:
    """Samples x symbols -> samples x PC scores, on genes shared with Q_mouse."""
    genes = expression.columns.intersection(q.index)
    return pd.DataFrame(expression[genes].values @ q.loc[genes].values,
                        index=expression.index, columns=q.columns), len(genes)


def evaluate(scores: pd.DataFrame, labels: pd.Series, train: pd.DataFrame) -> dict:
    """All panel statistics for one cohort or stratum (labels in SA/C)."""
    y = (labels == "SA").astype(int).values
    row = {"n_case": int(y.sum()), "n_control": int((1 - y).sum())}
    probabilities = transfer_scores(train[PCS], train["label"], scores[PCS], PCS)
    auc, low, high = bootstrap_auc_ci(y, probabilities, n_resamples=2000, seed=SEED)
    row.update(transfer_auc=auc, auc_ci_low=low, auc_ci_high=high,
               auc_p=stats.mannwhitneyu(probabilities[y == 1], probabilities[y == 0]).pvalue)
    tests = per_component_tests(scores[[f"PC{i}" for i in range(1, 8)]], labels)
    try:
        glm = glm_significance(scores, labels, PCS)
    except Exception:  # noqa: BLE001 - perfect separation in tiny strata
        glm = None
    matches = 0
    for pc in PCS:
        row[f"{pc}_g"] = tests.loc[pc, "hedges_g"]
        row[f"{pc}_g_low"] = tests.loc[pc, "hedges_g_ci_low"]
        row[f"{pc}_g_high"] = tests.loc[pc, "hedges_g_ci_high"]
        if glm is not None:
            row[f"{pc}_glm_coef"] = glm.loc[pc, "coef"]
            row[f"{pc}_glm_p"] = glm.loc[pc, "p_value"]
            matches += int(np.sign(glm.loc[pc, "coef"]) == DISCOVERY_SIGNS[pc])
    row["glm_signs_matching_discovery"] = f"{matches}/3" if glm is not None else "n/a"
    return row


def existing_cohorts() -> list[dict]:
    """Cohorts already analysed in the repository, from their committed scores."""
    scores = pd.concat([pd.read_csv(REPLICATION_DIR / "projected_scores.csv", index_col=0),
                        pd.read_csv(EXTENSION_DIR / "projected_scores.csv", index_col=0)])
    info = {
        "GSE111016": ("sarcopenia", "discovery (training cohort)", "male", "vastus lateralis (GEO)", 12484),
        "GSE111006": ("sarcopenia", "original validation", "male", "vastus lateralis (GEO)", 12484),
        "GSE111010": ("sarcopenia", "original validation", "male", "vastus lateralis (GEO)", 12484),
        "GSE167186": ("sarcopenia", "Experiment B extension", "male", "vastus lateralis (Perez 2022)", 8458),
        "GSE226151": ("sarcopenia", "Experiment B extension", "50% female",
                      "skeletal muscle; vastus lateralis per secondary sources, not in GEO record", 11913),
    }
    cohorts = []
    for dataset_id, (category, role, sex, muscle, genes) in info.items():
        part = scores[scores["dataset_id"] == dataset_id]
        cohorts.append({"dataset_id": dataset_id, "category": category, "role": role, "sex": sex,
                        "muscle": muscle, "assay": "RNA-seq", "genes_shared": genes, "scores": part,
                        "labels": part["label"], "contrast": "sarcopenia vs non-sarcopenic older adults",
                        "paired": False})
    # Sex for the one mixed-sex cohort, so it can be stratified.
    sex = load_cohort("GSE226151", restrict_to_groups=["sarcopenia", "healthy aged"]).metadata["sex"]
    cohorts[-1]["sex_by_sample"] = sex
    return cohorts


def panel_cohorts(q: pd.DataFrame) -> list[dict]:
    """Load every prepared cohort under PANEL_DIR, preprocess it, and project it onto Q_mouse.

    Returns one dict per cohort (scores, SA/C labels, sex per sample, assay, coverage) in the format of
    existing_cohorts(). Counts are summed and microarray probes averaged per symbol; counts are filtered
    and log-z-scored, microarrays only z-scored (they are already log2).
    """
    cohorts = []
    for directory in sorted(p for p in PANEL_DIR.iterdir() if (p / "meta.json").exists()):
        meta = json.loads((directory / "meta.json").read_text(encoding="utf-8"))
        samples = pd.read_csv(directory / "samples.csv", dtype={"sample_id": str}).set_index("sample_id")
        expression = pd.read_csv(directory / "expression.csv.gz", index_col=0)
        expression.index = expression.index.astype(str).str.upper()
        expression = expression.groupby(level=0).mean() if meta["assay"] != "rnaseq_counts" \
            else expression.groupby(level=0).sum()
        expression = expression[[c for c in expression.columns if c in samples.index]]
        if meta["assay"] == "rnaseq_counts":
            z = filter_log_zscore_genes_by_samples(expression)
        else:
            z = zscore_genes_by_samples(expression).replace([np.inf, -np.inf], np.nan).dropna()
        scores, genes = project(z.T, q)
        labels = samples.loc[scores.index, "label"].map({"case": "SA", "control": "C"})
        sex = samples.loc[scores.index, "sex"].fillna("").astype(str).str.lower()
        n_m, n_f = int((sex == "male").sum()), int((sex == "female").sum())
        cohorts.append({
            "dataset_id": meta["dataset_id"], "category": meta["endpoint_category"],
            "role": "transfer panel (new)", "contrast": meta["contrast"],
            "sex": "male" if n_f == 0 and n_m > 0 else ("female" if n_m == 0 and n_f > 0
                                                        else f"{n_m} M / {n_f} F" if n_m + n_f else "not recorded"),
            "muscle": "vastus lateralis", "muscle_evidence": meta.get("muscle_evidence", ""),
            "assay": "RNA-seq" if meta["assay"] == "rnaseq_counts" else "microarray",
            "platform": meta.get("platform", ""), "genes_shared": genes, "scores": scores,
            "labels": labels, "paired": bool(meta.get("paired", False)), "sex_by_sample": sex,
            "pmid": meta.get("pmid", ""), "notes": meta.get("notes", ""),
        })
    return cohorts


def main() -> None:
    """Evaluate the GSE111016-trained discovery model on every panel cohort (and sex strata), then write tables and the figure.

    Cohorts with fewer than MIN_PER_GROUP cases or controls in a stratum are skipped; AUC p-values are BH-adjusted across all rows.
    """
    out = ensure_dir(OUT)
    q = load_published_mouse_loadings()
    replication = pd.read_csv(REPLICATION_DIR / "projected_scores.csv", index_col=0)
    train = replication[replication["dataset_id"] == "GSE111016"]

    cohorts = existing_cohorts() + panel_cohorts(q)
    rows, properties = [], []
    for cohort in cohorts:
        properties.append({k: cohort.get(k, "") for k in
                           ("dataset_id", "category", "role", "contrast", "sex", "muscle", "assay",
                            "platform", "paired", "genes_shared", "pmid")})
        properties[-1]["coverage_pct"] = round(100 * cohort["genes_shared"] / len(q), 1)
        properties[-1]["n_case"] = int((cohort["labels"] == "SA").sum())
        properties[-1]["n_control"] = int((cohort["labels"] == "C").sum())
        if cohort["dataset_id"] == "GSE111016":
            continue  # training cohort: no transfer evaluation
        strata = [("all", cohort["labels"].index)]
        sex = cohort.get("sex_by_sample")
        if sex is not None and sex.isin(["male"]).any() and sex.isin(["female"]).any():
            strata += [("men only", sex.index[sex == "male"]), ("women only", sex.index[sex == "female"])]
        for stratum, index in strata:
            index = [i for i in index if i in cohort["scores"].index]
            labels = cohort["labels"].loc[index]
            if (labels == "SA").sum() < MIN_PER_GROUP or (labels == "C").sum() < MIN_PER_GROUP:
                continue
            row = {"dataset_id": cohort["dataset_id"], "category": cohort["category"],
                   "role": cohort["role"], "stratum": stratum, "paired_design": cohort["paired"]}
            row.update(evaluate(cohort["scores"].loc[index], labels, train))
            rows.append(row)

    table2 = pd.DataFrame(rows)
    table2["auc_p_bh_panel"] = multipletests(table2["auc_p"], method="fdr_bh")[1]
    table2["category"] = pd.Categorical(table2["category"], CATEGORY_ORDER + sorted(
        set(table2["category"]) - set(CATEGORY_ORDER)), ordered=True)
    table2 = table2.sort_values(["category", "dataset_id", "stratum"]).reset_index(drop=True)
    table1 = pd.DataFrame(properties)
    table1.to_csv(out / "table1_datasets.csv", index=False)
    table2.to_csv(out / "table2_transfer.csv", index=False)

    def fmt_g(r: pd.Series, pc: str) -> str:
        """Format a component's Hedges' g and CI from a Table 2 row as '+0.12 [-0.30, +0.50]'."""
        return f"{r[pc + '_g']:+.2f} [{r[pc + '_g_low']:+.2f}, {r[pc + '_g_high']:+.2f}]"

    lines = ["# Transfer panel: the paper's fixed PC3+PC4+PC6 model across vastus lateralis cohorts", "",
             "Model trained on GSE111016 only and applied unchanged. Case = more impaired / older / disused / "
             "diseased state. AUC > 0.5 = the model ranks cases above controls in the discovery direction. "
             "Exploratory; endpoints other than sarcopenia are different tasks and must not be pooled.", "",
             "## Table 1. Datasets", "",
             "| Dataset | Category | Role | Contrast | Case / control | Sex | Muscle | Assay | Q_mouse coverage |",
             "|---|---|---|---|---|---|---|---|---|"]
    for r in table1.itertuples():
        lines.append(f"| {r.dataset_id} | {r.category} | {r.role} | {r.contrast} | {r.n_case} / {r.n_control} | "
                     f"{r.sex} | {r.muscle} | {r.assay} | {r.coverage_pct}% |")
    lines += ["", "## Table 2. Transfer of the discovery model", "",
              "| Dataset | Category | Stratum | Case / control | Transfer AUC [95% CI] | AUC p (BH) | "
              "PC3 g [95% CI] | PC4 g [95% CI] | PC6 g [95% CI] | GLM signs = discovery |",
              "|---|---|---|---|---|---|---|---|---|---|"]
    for _, r in table2.iterrows():
        lines.append(f"| {r.dataset_id} | {r.category} | {r.stratum}{' (paired)' if r.paired_design else ''} | "
                     f"{r.n_case} / {r.n_control} | {r.transfer_auc:.2f} [{r.auc_ci_low:.2f}, {r.auc_ci_high:.2f}] | "
                     f"{r.auc_p_bh_panel:.3f} | {fmt_g(r, 'PC3')} | {fmt_g(r, 'PC4')} | {fmt_g(r, 'PC6')} | "
                     f"{r.glm_signs_matching_discovery} |")
    lines += ["", "Discovery reference (GSE111016, training cohort): Hedges' g PC3 −0.18, PC4 +0.65, PC6 −0.56; "
              "GLM signs +, +, −.", "",
              "Notes: paired before/after designs are scored as two groups (pairing ignored in the AUC). "
              "Hedges' g is univariate; GLM signs are conditional on the other two components, so they can "
              "differ. BH adjustment is across all rows of Table 2."]
    (out / "transfer_panel.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Figure: AUC forest plot grouped by category.
    plot = table2.copy()
    plot["label"] = plot["dataset_id"] + " · " + plot["stratum"]
    figure, axis = plt.subplots(figsize=(7.5, max(3, 0.32 * len(plot) + 1)))
    palette = dict(zip(CATEGORY_ORDER, ["#D55E00", "#CC79A7", "#0072B2", "#009E73", "#56B4E9",
                                        "#E69F00", "#F0E442", "#999999"]))
    positions = np.arange(len(plot))[::-1]
    for position, (_, r) in zip(positions, plot.iterrows()):
        colour = palette.get(str(r["category"]), "#333333")
        axis.errorbar(r["transfer_auc"], position, xerr=[[r["transfer_auc"] - r["auc_ci_low"]],
                                                           [r["auc_ci_high"] - r["transfer_auc"]]],
                      fmt="o", color=colour, capsize=2, markersize=4)
    axis.axvline(0.5, color="0.5", linestyle="--", linewidth=0.8)
    axis.set_yticks(positions, plot["label"], fontsize=7)
    axis.set_xlim(0, 1)
    axis.set_xlabel("Transfer AUC of the discovery model (95% bootstrap CI)")
    handles = [plt.Line2D([], [], marker="o", linestyle="", color=c, label=k)
               for k, c in palette.items() if k in set(plot["category"].astype(str))]
    axis.legend(handles=handles, frameon=False, fontsize=7, loc="lower right")
    axis.set_title("Paper's fixed model (PC3+PC4+PC6, trained on GSE111016) across vastus lateralis cohorts",
                   fontsize=8)
    figure.tight_layout()
    ensure_dir(FIGURES_DIR)
    figure.savefig(FIGURES_DIR / "fig8_transfer_panel.png", dpi=300, bbox_inches="tight")
    print(table2[["dataset_id", "category", "stratum", "n_case", "n_control", "transfer_auc", "auc_ci_low",
                  "auc_ci_high", "auc_p_bh_panel", "glm_signs_matching_discovery"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
