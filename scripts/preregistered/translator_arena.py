"""Pre-registered translator arena (docs/preregistration_translator_arena.md).

Many translators -- the paper's spaceflight model, other spaceflight muscles,
spaceflight non-muscle tissues, Earth mouse muscle models, random mouse axes,
a human-only baseline, a GTEx human ageing axis and an OXPHOS score -- are
evaluated with the same metric (case-vs-control AUC) on the same 31 human
vastus lateralis cohorts of the transfer panel.

Outputs: results/preregistered/translator_arena/ and
         results/figures/fig9_translator_arena.png, fig10_cohort_taxonomy.png
Run:     python scripts/preregistered/translator_arena.py
"""

from __future__ import annotations

import hashlib
import json
import sys
import warnings
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import gseapy as gp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import squareform
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score

from transcomp_r.analysis.statistics import hedges_g, transfer_scores
from transcomp_r.analysis.transcomp import fit_reference_pca_authors_convention, load_published_mouse_loadings
from transcomp_r.data.human import load_cohort, primary_comparison
from transcomp_r.data.mouse import build_mouse_matrix_in_human_symbols, preprocess_mouse_counts, to_human_symbols
from transcomp_r.data.mouse_disease import load_gse237099_counts, load_gse305875_counts, load_gse312514_counts
from transcomp_r.data.preprocessing import filter_log_zscore_genes_by_samples, zscore_genes_by_samples
from transcomp_r.data.registry import get_dataset
from transcomp_r.utils.paths import FIGURES_DIR, PREREGISTERED_DIR, PROJECT_ROOT, RAW_DIR, ensure_dir

sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "exploratory"))
from gtex_aging_test import load_gtex  # noqa: E402
from multitissue_spaceflight import load_dataset, panel  # noqa: E402
from reference_sensitivity import MUSCLES, load_reference  # noqa: E402

warnings.filterwarnings("ignore")
PLAN = PROJECT_ROOT / "docs" / "preregistration_translator_arena.md"
OUT = PREREGISTERED_DIR / "translator_arena"
PANEL_DIR = RAW_DIR / "transfer_panel"
TRAIN_ID = "GSE111016"
N_RANDOM = 500
SEED = 26
MUSCLE_WORDS = ("quadri", "soleus", "tibialis", "gastro", "EDL")


# ---------------------------------------------------------------- cohorts ---
def load_cohorts() -> tuple[dict[str, tuple[pd.DataFrame, pd.Series]], pd.Series]:
    """z-scored expression (samples x symbols) and SA/C labels for every panel cohort."""
    table1 = pd.read_csv(PROJECT_ROOT / "results" / "transfer_panel" / "table1_datasets.csv")
    category = table1.set_index("dataset_id")["category"]
    cohorts = {}
    for dataset_id in ["GSE111016", "GSE111006", "GSE111010", "GSE226151", "GSE167186"]:
        record = get_dataset(dataset_id)
        case, control = primary_comparison(record)
        restrict = [case, control] if record.role == "extension" else None
        cohorts[dataset_id] = load_cohort(dataset_id, restrict_to_groups=restrict).binary(case, control)
    for directory in sorted(p for p in PANEL_DIR.iterdir() if (p / "meta.json").exists()):
        meta = json.loads((directory / "meta.json").read_text(encoding="utf-8"))
        samples = pd.read_csv(directory / "samples.csv", dtype={"sample_id": str}).set_index("sample_id")
        expression = pd.read_csv(directory / "expression.csv.gz", index_col=0)
        expression.index = expression.index.astype(str).str.upper()
        counts = meta["assay"] == "rnaseq_counts"
        expression = expression.groupby(level=0).sum() if counts else expression.groupby(level=0).mean()
        expression = expression[[c for c in expression.columns if c in samples.index]]
        z = filter_log_zscore_genes_by_samples(expression) if counts else \
            zscore_genes_by_samples(expression).replace([np.inf, -np.inf], np.nan).dropna()
        labels = samples.loc[z.columns, "label"].map({"case": "SA", "control": "C"})
        cohorts[meta["dataset_id"]] = (z.T, labels)
    return cohorts, category


# ------------------------------------------------------------ translators ---
def mouse_axes(x: pd.DataFrame) -> pd.DataFrame:
    """Authors' transposed PCA (80 % rule) of a mouse matrix in human symbols."""
    loadings, _, _ = fit_reference_pca_authors_convention(x, 0.80)
    return loadings


def build_translators() -> dict[str, dict]:
    """Build the trained mouse-based translators T0-T4 as {name: {"group", "axes"}} (axes = genes x components).

    T0/T1 use the published Q_mouse; T2-T4 refit the PCA on other spaceflight muscle, spaceflight
    non-muscle and Earth mouse muscle datasets. Datasets that fail to load are skipped with a message.
    """
    q = load_published_mouse_loadings()
    translators = {
        "T0 paper: OSD-103 PC3+PC4+PC6": {"group": "T0", "axes": q[["PC3", "PC4", "PC6"]]},
        "T1 OSD-103 all 7 PCs": {"group": "T1", "axes": q},
    }
    for acc, tissue, mission in MUSCLES:
        if acc == "OSD-103":
            continue
        try:
            x, _ = load_reference(acc)
            translators[f"T2 spaceflight {tissue} {acc}"] = {"group": "T2", "axes": mouse_axes(x)}
        except Exception as exc:  # noqa: BLE001
            print(f"  T2 {acc} skipped: {exc}")
    for acc, (tissue, mission) in panel().items():
        if any(w.lower() in tissue.lower() for w in MUSCLE_WORDS) or acc in ("OSD-684", "OSD-937"):
            continue
        try:
            x, _ = load_dataset(acc)
            if x is not None and len(x) >= 6:
                translators[f"T3 spaceflight {tissue} {acc}"] = {"group": "T3", "axes": mouse_axes(x)}
        except Exception as exc:  # noqa: BLE001
            print(f"  T3 {acc} skipped: {exc}")
    for name, loader in (("hindlimb unloading GSE237099", load_gse237099_counts),
                         ("aged-mouse diet GSE305875", load_gse305875_counts),
                         ("denervation GSE312514", load_gse312514_counts)):
        counts = loader()[0]
        translators[f"T4 Earth muscle {name}"] = {"group": "T4",
                                                 "axes": mouse_axes(to_human_symbols(preprocess_mouse_counts(counts)))}
    return translators


def random_axes(rng: np.random.Generator, genes: pd.Index) -> list[pd.DataFrame]:
    """T5: 3 random directions in the span of OSD-103, built like the authors' gene scores."""
    mouse, _ = build_mouse_matrix_in_human_symbols()
    shared = mouse.columns.intersection(genes)
    transposed = mouse[shared].T
    centred = transposed - transposed.mean(axis=0)
    return [pd.DataFrame(centred.values @ rng.standard_normal((centred.shape[1], 3)), index=shared,
                         columns=["R1", "R2", "R3"]) for _ in range(N_RANDOM)]


# ------------------------------------------------------------- evaluation ---
def project(expression: pd.DataFrame, axes: pd.DataFrame) -> pd.DataFrame:
    """Project samples x genes expression onto gene-by-component axes over the shared genes."""
    genes = expression.columns.intersection(axes.index)
    return pd.DataFrame(expression[genes].values @ axes.loc[genes].values,
                        index=expression.index, columns=axes.columns)


def trained_aucs(axes: pd.DataFrame, cohorts: dict, evaluation: list[str]) -> dict[str, float]:
    """Fit a logistic model on the axes in the training cohort (TRAIN_ID) and return its case-vs-control AUC in each evaluation cohort."""
    train_expression, train_labels = cohorts[TRAIN_ID]
    train_scores = project(train_expression, axes)
    out = {}
    for dataset_id in evaluation:
        expression, labels = cohorts[dataset_id]
        scores = project(expression, axes)
        probability = transfer_scores(train_scores, train_labels, scores, list(axes.columns))
        out[dataset_id] = roc_auc_score((labels == "SA").astype(int), probability)
    return out


def direct_aucs(score_function, cohorts: dict, evaluation: list[str]) -> dict[str, float]:
    """AUC of an untrained score (expression -> one value per sample, higher = case) in each evaluation cohort."""
    out = {}
    for dataset_id in evaluation:
        expression, labels = cohorts[dataset_id]
        out[dataset_id] = roc_auc_score((labels == "SA").astype(int), score_function(expression))
    return out


def gtex_age_vector() -> pd.Series:
    """Per-gene age slope in GTEx muscle (T7 ageing axis), adjusted for sex, Hardy scale, ischaemic time and RIN.

    Covariates are regressed out of both expression and age, then the slope is the residual
    covariance over the residual age variance, so a higher projection means older.
    """
    z, cov = load_gtex()
    design = pd.get_dummies(cov[["sex", "hardy"]].astype(str), drop_first=True).astype(float)
    design["isch"], design["rin"], design["c"] = cov["isch"], cov["rin"], 1.0
    zr = z.values - design.values @ np.linalg.lstsq(design.values, z.values, rcond=None)[0]
    age = cov["age"].values.astype(float)
    ar = age - design.values @ np.linalg.lstsq(design.values, age, rcond=None)[0]
    return pd.Series((zr * ar[:, None]).sum(0) / (ar ** 2).sum(), index=z.columns)


def overall(aucs: pd.Series, category: pd.Series) -> tuple[float, pd.Series]:
    """Median AUC per cohort category and their unweighted mean (the plan's category and overall scores)."""
    by_category = aucs.groupby(category.reindex(aucs.index)).median()
    return float(by_category.mean()), by_category


def sha256(path: Path) -> str:
    """Hex SHA-256 of a file's bytes; used to fingerprint the plan and this script in run_info.txt."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    """Evaluate all translators on the panel, compare T0 with the T5 random null (P1-P4), save tables and figures.

    P1-P4 and the translator definitions are pre-registered; the cohort taxonomy (cosine/dendrogram) is exploratory.
    """
    out = ensure_dir(OUT)
    rng = np.random.default_rng(SEED)
    cohorts, category = load_cohorts()
    evaluation = [c for c in cohorts if c != TRAIN_ID]
    category = category.reindex(evaluation)
    print(f"{len(evaluation)} evaluation cohorts; categories: {category.value_counts().to_dict()}")

    print("Building translators ...")
    translators = build_translators()
    train_expression, _ = cohorts[TRAIN_ID]
    pca = PCA(n_components=7, random_state=0).fit(train_expression.values)
    translators["T6 human-only: GSE111016 PCs"] = {
        "group": "T6", "axes": pd.DataFrame(pca.components_.T, index=train_expression.columns,
                                            columns=[f"H{i + 1}" for i in range(7)])}

    rows = {}
    for name, spec in translators.items():
        rows[name] = trained_aucs(spec["axes"], cohorts, evaluation)
        print(f"  {name}: {np.mean(list(rows[name].values())):.3f}")
    age = gtex_age_vector()
    rows["T7 human ageing axis (GTEx)"] = direct_aucs(
        lambda e: e[e.columns.intersection(age.index)].values @ age.reindex(e.columns.intersection(age.index)).values,
        cohorts, evaluation)
    hallmark = gp.get_library(name="MSigDB_Hallmark_2020", organism="Human")
    oxphos = {g.upper() for g in hallmark["Oxidative Phosphorylation"]}
    rows["T8 OXPHOS score (lower = case)"] = direct_aucs(
        lambda e: -e[[g for g in e.columns if g in oxphos]].mean(axis=1).values, cohorts, evaluation)
    groups = {name: spec["group"] for name, spec in translators.items()}
    groups["T7 human ageing axis (GTEx)"], groups["T8 OXPHOS score (lower = case)"] = "T7", "T8"

    auc = pd.DataFrame(rows).T[evaluation]
    summary = []
    for name in auc.index:
        score, by_category = overall(auc.loc[name], category)
        summary.append({"translator": name, "group": groups[name], "overall": score,
                        **{f"median_{k}": v for k, v in by_category.items()}})
    summary = pd.DataFrame(summary).sort_values("overall", ascending=False)

    # T5 null (P1): 500 random 3-axis translators, scored like trained ones, give the null for T0's overall score.
    print("Random-axis null ...")
    null_scores, null_by_category = [], []
    for axes in random_axes(rng, load_published_mouse_loadings().index):
        aucs = pd.Series(trained_aucs(axes, cohorts, evaluation))
        score, by_category = overall(aucs, category)
        null_scores.append(score)
        null_by_category.append(by_category)
    null_scores = np.array(null_scores)
    null_by_category = pd.DataFrame(null_by_category)
    t0 = summary.set_index("translator").loc["T0 paper: OSD-103 PC3+PC4+PC6"]
    p1 = {"T0_overall": t0["overall"], "null_mean": null_scores.mean(),
          "null_95th": np.percentile(null_scores, 95),
          "T0_percentile": float((null_scores < t0["overall"]).mean() * 100),
          "empirical_p_one_sided": float((1 + (null_scores >= t0["overall"]).sum()) / (1 + len(null_scores)))}
    per_category_null = pd.DataFrame({
        "T0_median": [t0[f"median_{c}"] for c in null_by_category.columns],
        "null_95th": null_by_category.quantile(0.95).values,
        "T0_percentile": [float((null_by_category[c] < t0[f"median_{c}"]).mean() * 100)
                          for c in null_by_category.columns]}, index=null_by_category.columns)

    # P2-P4
    s = summary.set_index("translator")
    t1_rank = int((s.loc[s["group"].isin(["T1", "T2"]), "overall"] > s.loc["T1 OSD-103 all 7 PCs", "overall"]).sum() + 1)
    p2 = {"T1_rank_among_spaceflight_muscles": t1_rank, "n_spaceflight_muscles": int(s["group"].isin(["T1", "T2"]).sum())}
    p3 = {g: float(s.loc[s["group"] == g, "overall"].median()) for g in ("T2", "T3", "T4")}
    p4 = s.loc[["T0 paper: OSD-103 PC3+PC4+PC6", "T1 OSD-103 all 7 PCs", "T6 human-only: GSE111016 PCs",
                "T7 human ageing axis (GTEx)"]].drop(columns="group")

    # Exploratory taxonomy in the published mouse space
    q = load_published_mouse_loadings()
    directions = {}
    for dataset_id in evaluation:
        expression, labels = cohorts[dataset_id]
        scores = project(expression, q)
        case = (labels == "SA").values
        directions[dataset_id] = [hedges_g(scores.loc[case, pc].values, scores.loc[~case, pc].values) for pc in q.columns]
    directions = pd.DataFrame(directions, index=q.columns).T
    unit = directions.div(np.linalg.norm(directions.values, axis=1), axis=0)
    cosine = unit @ unit.T

    auc.to_csv(out / "auc_matrix.csv")
    summary.to_csv(out / "summary.csv", index=False)
    pd.DataFrame({"overall": null_scores}).to_csv(out / "t5_null_overall.csv", index=False)
    per_category_null.to_csv(out / "p1_per_category_null.csv")
    pd.Series({**p1, **p2, **{f"P3_median_overall_{k}": v for k, v in p3.items()}}).to_csv(out / "primary_comparisons.csv", header=["value"])
    p4.to_csv(out / "p4_mouse_vs_human.csv")
    directions.to_csv(out / "taxonomy_directions.csv")
    cosine.to_csv(out / "taxonomy_cosine.csv")
    (out / "run_info.txt").write_text("\n".join([
        f"run_utc: {datetime.now(timezone.utc).isoformat(timespec='seconds')}",
        f"plan_sha256: {sha256(PLAN)}", f"script_sha256: {sha256(Path(__file__))}",
        f"n_evaluation_cohorts: {len(evaluation)}", f"n_translators: {len(auc)}", f"n_random: {N_RANDOM}",
    ]) + "\n", encoding="utf-8")

    # Figures
    ensure_dir(FIGURES_DIR)
    cats = [c for c in ["ageing", "disease_related_weakness", "exercise_training", "frailty", "sarcopenia",
                        "disuse_immobilization", "disuse_unloading", "disuse_bed_rest"] if f"median_{c}" in summary]
    heat = summary.set_index("translator")[[f"median_{c}" for c in cats] + ["overall"]]
    figure, axis = plt.subplots(figsize=(9, 0.28 * len(heat) + 1.5))
    image = axis.imshow(heat.values, cmap="RdBu_r", vmin=0.3, vmax=0.9, aspect="auto")
    axis.set_xticks(range(heat.shape[1]), cats + ["overall"], rotation=35, ha="right", fontsize=7)
    axis.set_yticks(range(len(heat)), heat.index, fontsize=6)
    for i in range(heat.shape[0]):
        for j in range(heat.shape[1]):
            axis.text(j, i, f"{heat.values[i, j]:.2f}", ha="center", va="center", fontsize=5)
    figure.colorbar(image, ax=axis, fraction=0.03, label="median AUC")
    axis.set_title(f"Translator arena (31 cohorts). T5 random null: overall mean {null_scores.mean():.2f}, "
                   f"95th pct {np.percentile(null_scores, 95):.2f}", fontsize=8)
    figure.tight_layout()
    figure.savefig(FIGURES_DIR / "fig9_translator_arena.png", dpi=300, bbox_inches="tight")
    plt.close(figure)
    distance = (1 - cosine.values).clip(0)
    np.fill_diagonal(distance, 0)
    tree = linkage(squareform(distance, checks=False), method="average")
    figure, axis = plt.subplots(figsize=(8, 4))
    dendrogram(tree, labels=[f"{d} ({category[d]})" for d in cosine.index], leaf_rotation=90, leaf_font_size=6, ax=axis)
    axis.set_ylabel("1 - cosine of case-control direction (7 mouse PCs)")
    axis.set_title("Exploratory: which human muscle states look alike in the spaceflight coordinate system", fontsize=8)
    figure.tight_layout()
    figure.savefig(FIGURES_DIR / "fig10_cohort_taxonomy.png", dpi=300, bbox_inches="tight")

    pd.set_option("display.width", 220)
    print("\nSUMMARY\n", summary.round(3).to_string(index=False))
    print("\nP1", {k: round(v, 3) for k, v in p1.items()})
    print(per_category_null.round(3).to_string())
    print("P2", p2, "\nP3", {k: round(v, 3) for k, v in p3.items()})
    print("P4\n", p4.round(3).to_string())


if __name__ == "__main__":
    main()
