"""Pre-registered test: is the translatable unit a pathway rather than a component?

Implements docs/preregistration_pathway_translation.md exactly. Both files are
hashed before the first run and the hashes are written next to the results.

Analyses (see the plan for predictions and interpretation rules):
  H-A  random-effects meta-analysis of pathway scores vs PC1-PC7 (5 sarcopenia cohorts)
  H-B  adjusted logistic regression on the OXPHOS score, pooled and leave-one-out
  H-C  the same test in the independent frailty cohort GSE144304
  H-D  the five pathway scores in the mouse, flight vs ground (OSD-103)
  H-E  TransComp-R restricted to pathway genes vs the published components

Inputs:  the repository's registry cohorts, GSE144304, OSD-103, MSigDB Hallmark
Outputs: results/preregistered/pathway_translation/
Run:     python scripts/preregistered/pathway_translation.py   (needs internet for the gene sets)
"""

from __future__ import annotations

import hashlib
from datetime import datetime, timezone
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

from transcomp_r.analysis.heterogeneity import hedges_g_variance, random_effects_meta
from transcomp_r.analysis.nested_cv import nested_cv_auc
from transcomp_r.analysis.statistics import bootstrap_auc_ci, hedges_g, hedges_g_ci, transfer_scores
from transcomp_r.analysis.transcomp import (
    fit_reference_pca_authors_convention,
    load_published_mouse_loadings,
)
from transcomp_r.data.human import CASE, load_cohort, primary_comparison
from transcomp_r.data.mouse import build_mouse_matrix_in_human_symbols
from transcomp_r.data.preprocessing import collapse_duplicate_symbols, filter_log_zscore_genes_by_samples
from transcomp_r.data.geo import read_series_matrix_characteristics
from transcomp_r.data.registry import get_dataset
from transcomp_r.utils.config import load_analysis_config
from transcomp_r.utils.paths import PREREGISTERED_DIR, PROJECT_ROOT, RAW_DIR, ensure_dir

PLAN = PROJECT_ROOT / "docs" / "preregistration_pathway_translation.md"
OUT = PREREGISTERED_DIR / "pathway_translation"
SARCOPENIA_COHORTS = ["GSE111016", "GSE111006", "GSE111010", "GSE226151", "GSE167186"]
DISCOVERY_ID = "GSE111016"
FRAILTY_DIR = RAW_DIR / "prereg_GSE144304"

# Programme -> (Hallmark set, predicted direction in cases). Fixed in the plan.
PROGRAMMES = {
    "oxidative_phosphorylation": ("HALLMARK_OXIDATIVE_PHOSPHORYLATION", "down"),
    "fatty_acid_metabolism": ("HALLMARK_FATTY_ACID_METABOLISM", "down"),
    "inflammatory_response": ("HALLMARK_INFLAMMATORY_RESPONSE", "up"),
    "interferon_gamma_response": ("HALLMARK_INTERFERON_GAMMA_RESPONSE", "up"),
    "unfolded_protein_response": ("HALLMARK_UNFOLDED_PROTEIN_RESPONSE", "up"),
}
PRIMARY = "oxidative_phosphorylation"


def sha256(path: Path) -> str:
    """Hex SHA-256 of a file's bytes; used to fingerprint the plan and this script in run_info.txt."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def holm(pvalues: np.ndarray) -> np.ndarray:
    """Holm step-down adjusted p-values, returned in the input order (capped at 1)."""
    order = np.argsort(pvalues)
    adjusted = np.empty(len(pvalues))
    running = 0.0
    for rank, index in enumerate(order):
        running = max(running, min(1.0, (len(pvalues) - rank) * pvalues[index]))
        adjusted[index] = running
    return adjusted


def load_gene_sets() -> dict[str, set[str]]:
    """Hallmark sets from Enrichr; abort rather than substitute (plan)."""
    library = gp.get_library(name="MSigDB_Hallmark_2020", organism="Human")
    lookup = {key.upper().replace(" ", "_"): {g.upper() for g in genes} for key, genes in library.items()}
    sets = {}
    for programme, (name, _) in PROGRAMMES.items():
        short = name.replace("HALLMARK_", "")
        hits = [key for key in lookup if key == short or key == name]
        if not hits:
            raise RuntimeError(f"Gene set {name} not found in MSigDB_Hallmark_2020; aborting as pre-registered.")
        sets[programme] = lookup[hits[0]]
    return sets


def pathway_scores(expression: pd.DataFrame, sets: dict[str, set[str]]) -> pd.DataFrame:
    """Mean z-scored expression of each programme's genes present in the cohort."""
    return pd.DataFrame(
        {programme: expression[[g for g in expression.columns if g in genes]].mean(axis=1)
         for programme, genes in sets.items()},
        index=expression.index,
    )


def load_sarcopenia_cohorts() -> dict[str, tuple[pd.DataFrame, pd.Series, pd.DataFrame]]:
    """Load the five SARCOPENIA_COHORTS as {dataset_id: (z-scored expression, case/control labels, metadata)}.

    Extension cohorts are restricted to their case and control groups before preprocessing
    (the plan removes extra groups first, as in Experiment B).
    """
    cohorts = {}
    for dataset_id in SARCOPENIA_COHORTS:
        record = get_dataset(dataset_id)
        case, control = primary_comparison(record)
        restrict = [case, control] if record.role == "extension" else None
        cohort = load_cohort(dataset_id, restrict_to_groups=restrict)
        expression, labels = cohort.binary(case, control)
        cohorts[dataset_id] = (expression, labels, cohort.metadata.loc[labels.index])
    return cohorts


def load_frailty_cohort() -> tuple[pd.DataFrame, pd.Series, pd.DataFrame]:
    """GSE144304, (pre-)frail vs fit; same preprocessing as the PC2 test."""
    meta = read_series_matrix_characteristics(FRAILTY_DIR / "GSE144304_series_matrix.txt.gz")
    meta = meta[meta["group"].isin(["Frail", "Fit"])].copy()
    counts = pd.read_csv(FRAILTY_DIR / "GSE144304_JoinedCounts.txt.gz", sep="\t", index_col=0)
    counts = counts[~counts.index.astype(str).str.startswith("__")]
    mapping = {}
    for gsm, title in zip(meta["gsm"], meta["title"]):
        sample = title.split("_")[0]
        hits = [c for c in counts.columns if c.split("_")[0] == sample]
        if len(hits) != 1:
            raise ValueError(f"Cannot match {title!r}")
        mapping[hits[0]] = gsm
    counts = counts[list(mapping)].rename(columns=mapping)
    annotation = pd.read_csv(RAW_DIR / "human_ensembl_to_symbol.csv").drop_duplicates("ensembl")
    symbol = annotation.set_index("ensembl")["symbol"].str.upper()
    counts.index = counts.index.astype(str).str.split(".").str[0]
    counts = counts[counts.index.isin(symbol.index)]
    counts.index = symbol.loc[counts.index].values
    expression = collapse_duplicate_symbols(filter_log_zscore_genes_by_samples(counts)).T
    meta = meta.set_index("gsm").loc[expression.index]
    labels = pd.Series(np.where(meta["group"] == "Frail", CASE, "C"), index=expression.index)
    meta = meta.rename(columns={"gender": "sex"})
    meta["sex"] = meta["sex"].str.lower()
    return expression, labels, meta


def meta_table(values: dict[str, pd.DataFrame], cohorts: dict, label: str) -> pd.DataFrame:
    """Random-effects meta-analysis of Hedges' g for every column of `values`."""
    columns = next(iter(values.values())).columns
    rows = []
    for column in columns:
        effects, variances, per_cohort = [], [], []
        for dataset_id, frame in values.items():
            labels = cohorts[dataset_id][1]
            case = (labels == CASE).values
            g = hedges_g(frame.loc[case, column].values, frame.loc[~case, column].values)
            effects.append(g)
            variances.append(hedges_g_variance(g, int(case.sum()), int((~case).sum())))
            per_cohort.append(f"{dataset_id}:{g:+.2f}")
        result = random_effects_meta(np.array(effects), np.array(variances))
        rows.append({"feature": column, "kind": label, "pooled_g": result.pooled, "ci_low": result.ci_low,
                     "ci_high": result.ci_high, "p_value": result.p_value, "i_squared": result.i_squared,
                     "tau_squared": result.tau_squared, "n_cohorts": result.n_studies,
                     "per_cohort_g": "; ".join(per_cohort)})
    return pd.DataFrame(rows)


def adjusted_logistic(score: pd.Series, labels: pd.Series, meta: pd.DataFrame) -> tuple[float, float]:
    """Logistic regression case ~ standardised score + age (+ male); returns (coefficient, std. error) of the score.

    Sex is added only where it is recorded for every sample and takes more than one value.
    """
    design = pd.DataFrame({"score": (score - score.mean()) / score.std(ddof=1)}, index=score.index)
    design["age"] = meta["age"].astype(float).values
    sex = meta["sex"]
    if sex.notna().all() and sex.nunique() > 1:
        design["male"] = (sex == "male").astype(float).values
    fit = sm.Logit((labels == CASE).astype(float).values,
                   sm.add_constant(design.astype(float), has_constant="add")).fit(disp=0)
    return float(fit.params["score"]), float(fit.bse["score"])


def main() -> None:
    """Run H-A to H-E in order, write the CSVs, verdicts and run_info.txt (plan and script hashes) to OUT.

    The prediction_met flags encode the success criteria written in the pre-registration.
    """
    out = ensure_dir(OUT)
    config = load_analysis_config()
    sets = load_gene_sets()
    print("Gene sets: " + ", ".join(f"{k} ({len(v)} genes)" for k, v in sets.items()))

    cohorts = load_sarcopenia_cohorts()
    q_mouse = load_published_mouse_loadings()
    scores_pathway, scores_pc = {}, {}
    for dataset_id, (expression, _, _) in cohorts.items():
        scores_pathway[dataset_id] = pathway_scores(expression, sets)
        genes = expression.columns.intersection(q_mouse.index)
        scores_pc[dataset_id] = pd.DataFrame(expression[genes].values @ q_mouse.loc[genes].values,
                                             index=expression.index, columns=q_mouse.columns)

    # ---- H-A ----------------------------------------------------------------
    print("\nH-A  Meta-analysis across the five sarcopenia cohorts")
    ha = pd.concat([meta_table(scores_pathway, cohorts, "pathway"),
                    meta_table(scores_pc, cohorts, "component")], ignore_index=True)
    # Plan: OXPHOS is the single primary test; Holm is applied only across the four secondary programmes.
    secondary = ha[(ha["kind"] == "pathway") & (ha["feature"] != PRIMARY)]
    ha.loc[secondary.index, "p_holm_secondary"] = holm(secondary["p_value"].values)
    primary_row = ha[(ha["kind"] == "pathway") & (ha["feature"] == PRIMARY)].iloc[0]
    components = ha[ha["kind"] == "component"]
    strongest = components.iloc[components["pooled_g"].abs().values.argmax()]
    ha_verdict = {
        "primary_programme": PRIMARY, "pooled_g": primary_row["pooled_g"],
        "p_value": primary_row["p_value"], "i_squared": primary_row["i_squared"],
        "strongest_component": strongest["feature"], "component_pooled_g": strongest["pooled_g"],
        "component_i_squared": strongest["i_squared"],
        "prediction_met": bool(primary_row["p_value"] < 0.05
                               and primary_row["i_squared"] < strongest["i_squared"]),
    }
    print(ha[["feature", "kind", "pooled_g", "p_value", "i_squared"]].round(4).to_string(index=False))
    print(f"  prediction met: {ha_verdict['prediction_met']}")

    # ---- H-B ----------------------------------------------------------------
    print("\nH-B  Adjusted logistic regression on the primary programme")
    per_cohort = []
    for dataset_id, (_, labels, meta) in cohorts.items():
        coef, se = adjusted_logistic(scores_pathway[dataset_id][PRIMARY], labels, meta)
        per_cohort.append({"dataset_id": dataset_id, "log_odds_per_sd": coef, "std_err": se,
                           "n_case": int((labels == CASE).sum()), "n_control": int((labels != CASE).sum())})
    per_cohort = pd.DataFrame(per_cohort)
    pooled_rows = []
    for label, ids in [("all five", SARCOPENIA_COHORTS)] + [(f"leave out {c}", [x for x in SARCOPENIA_COHORTS if x != c])
                                                            for c in SARCOPENIA_COHORTS]:
        part = per_cohort[per_cohort["dataset_id"].isin(ids)]
        result = random_effects_meta(part["log_odds_per_sd"].values, part["std_err"].values ** 2)
        pooled_rows.append({"cohort_set": label, "pooled_log_odds_per_sd": result.pooled,
                            "odds_ratio_per_sd": np.exp(result.pooled), "ci_low": np.exp(result.ci_low),
                            "ci_high": np.exp(result.ci_high), "p_value": result.p_value,
                            "i_squared": result.i_squared})
    pooled = pd.DataFrame(pooled_rows)
    n_negative = int((per_cohort["log_odds_per_sd"] < 0).sum())
    # Success criteria as written in the plan: pooled OR < 1, p < 0.05 and a negative sign in >= 4 of 5 cohorts.
    hb_verdict = {"pooled_or_per_sd": pooled.iloc[0]["odds_ratio_per_sd"], "p_value": pooled.iloc[0]["p_value"],
                  "n_cohorts_negative": n_negative,
                  "prediction_met": bool(pooled.iloc[0]["odds_ratio_per_sd"] < 1
                                         and pooled.iloc[0]["p_value"] < 0.05 and n_negative >= 4)}
    print(per_cohort.round(3).to_string(index=False))
    print(pooled.round(4).to_string(index=False))
    print(f"  prediction met: {hb_verdict['prediction_met']}")

    # ---- H-C ----------------------------------------------------------------
    print("\nH-C  Independent phenotype: GSE144304 (pre-)frail vs fit")
    frail_expression, frail_labels, frail_meta = load_frailty_cohort()
    frail_scores = pathway_scores(frail_expression, sets)
    coef, se = adjusted_logistic(frail_scores[PRIMARY], frail_labels, frail_meta)
    case = (frail_labels == CASE).values
    g = hedges_g(frail_scores.loc[case, PRIMARY].values, frail_scores.loc[~case, PRIMARY].values)
    low, high = hedges_g_ci(g, int(case.sum()), int((~case).sum()))
    # Plan: one-sided test for a negative OXPHOS coefficient (alpha 0.05); the other programmes below are descriptive.
    hc = pd.DataFrame([{"programme": PRIMARY, "coef": coef, "std_err": se,
                        "odds_ratio_per_sd": np.exp(coef), "p_one_sided_negative": float(stats.norm.cdf(coef / se)),
                        "hedges_g": g, "g_ci_low": low, "g_ci_high": high,
                        "n_case": int(case.sum()), "n_control": int((~case).sum()),
                        "prediction_met": bool(coef < 0 and stats.norm.cdf(coef / se) < 0.05)}])
    all_frail = []
    for programme in PROGRAMMES:
        gg = hedges_g(frail_scores.loc[case, programme].values, frail_scores.loc[~case, programme].values)
        all_frail.append({"programme": programme, "hedges_g": gg,
                          "mannwhitney_p": stats.mannwhitneyu(frail_scores.loc[case, programme],
                                                              frail_scores.loc[~case, programme]).pvalue})
    print(hc.round(4).to_string(index=False))
    print(pd.DataFrame(all_frail).round(3).to_string(index=False))

    # ---- H-D ----------------------------------------------------------------
    print("\nH-D  Mouse OSD-103, flight vs ground")
    mouse, group = build_mouse_matrix_in_human_symbols()
    mouse_scores = pathway_scores(mouse, sets)
    flight = (group.loc[mouse.index] == "Flight").values
    hd = []
    for programme, (_, direction) in PROGRAMMES.items():
        a, b = mouse_scores.loc[flight, programme].values, mouse_scores.loc[~flight, programme].values
        test = stats.ttest_ind(a, b)
        hd.append({"programme": programme, "predicted_in_cases": direction, "mean_flight": a.mean(),
                   "mean_ground": b.mean(), "t": test.statistic, "p_two_sided": test.pvalue,
                   "hedges_g_flight_minus_ground": hedges_g(a, b)})
    hd = pd.DataFrame(hd)
    hd_verdict = {"oxphos_lower_in_flight": bool(hd.loc[hd.programme == PRIMARY, "hedges_g_flight_minus_ground"].iloc[0] < 0),
                  "p_two_sided": float(hd.loc[hd.programme == PRIMARY, "p_two_sided"].iloc[0])}
    print(hd.round(4).to_string(index=False))

    # ---- H-E ----------------------------------------------------------------
    print("\nH-E  TransComp-R restricted to pathway genes")
    # The plan labels H-E exploratory-confirmatory (weakest power); both spaces are fitted on GSE111016 only.
    pathway_genes = sorted(set().union(*sets.values()))
    mouse_restricted = mouse[[g for g in mouse.columns if g in set(pathway_genes)]]
    q_restricted, variance, n_pcs = fit_reference_pca_authors_convention(
        mouse_restricted, config["mouse_pca"]["variance_target"])
    nested_settings = config["extension"]["nested_cv"]
    rows = []
    for name, q in (("published full-gene Q_mouse", q_mouse), ("pathway-restricted Q_mouse", q_restricted)):
        projected = {}
        for dataset_id, (expression, _, _) in cohorts.items():
            genes = expression.columns.intersection(q.index)
            projected[dataset_id] = pd.DataFrame(expression[genes].values @ q.loc[genes].values,
                                                 index=expression.index, columns=q.columns)
        discovery_scores = projected[DISCOVERY_ID]
        discovery_labels = cohorts[DISCOVERY_ID][1]
        validation_scores = pd.concat([projected[d] for d in SARCOPENIA_COHORTS if d != DISCOVERY_ID])
        validation_labels = pd.concat([cohorts[d][1] for d in SARCOPENIA_COHORTS if d != DISCOVERY_ID])
        components = list(q.columns)
        probabilities = transfer_scores(discovery_scores, discovery_labels, validation_scores, components)
        y = (validation_labels == CASE).astype(int).values
        auc, low, high = bootstrap_auc_ci(y, probabilities, n_resamples=2000,
                                          seed=config["extension"]["bootstrap_seed"])
        nested = nested_cv_auc(discovery_scores, discovery_labels, n_outer_folds=nested_settings["n_outer_folds"],
                               n_repeats=nested_settings["n_repeats"],
                               lasso_repeats=nested_settings["lasso_repeats"], seed=nested_settings["seed"])
        rows.append({"space": name, "n_components": len(components), "genes": int(len(q)),
                     "transfer_auc": auc, "auc_ci_low": low, "auc_ci_high": high,
                     "nested_auc_discovery": nested.auc_nested, "naive_auc_discovery": nested.auc_naive})
    he = pd.DataFrame(rows)
    he_verdict = {"pathway_auc_higher": bool(he.iloc[1]["transfer_auc"] > he.iloc[0]["transfer_auc"]),
                  "difference": float(he.iloc[1]["transfer_auc"] - he.iloc[0]["transfer_auc"])}
    print(he.round(4).to_string(index=False))

    verdicts = pd.DataFrame([
        {"analysis": "H-A consistency vs components", **ha_verdict},
        {"analysis": "H-B adjusted pooled effect", **hb_verdict},
        {"analysis": "H-C independent frailty cohort", "prediction_met": bool(hc.iloc[0]["prediction_met"]),
         "p_one_sided": hc.iloc[0]["p_one_sided_negative"], "hedges_g": hc.iloc[0]["hedges_g"]},
        {"analysis": "H-D mouse carries the programme", **hd_verdict},
        {"analysis": "H-E pathway-restricted transfer", **he_verdict},
    ])

    ha.to_csv(out / "ha_meta_analysis.csv", index=False)
    per_cohort.to_csv(out / "hb_per_cohort.csv", index=False)
    pooled.to_csv(out / "hb_pooled.csv", index=False)
    hc.to_csv(out / "hc_frailty_primary.csv", index=False)
    pd.DataFrame(all_frail).to_csv(out / "hc_frailty_all_programmes.csv", index=False)
    hd.to_csv(out / "hd_mouse.csv", index=False)
    he.to_csv(out / "he_pathway_restricted_transfer.csv", index=False)
    verdicts.to_csv(out / "verdicts.csv", index=False)
    pd.concat([frame.assign(dataset_id=d) for d, frame in scores_pathway.items()]).to_csv(out / "pathway_scores.csv")
    (out / "run_info.txt").write_text("\n".join([
        f"run_utc: {datetime.now(timezone.utc).isoformat(timespec='seconds')}",
        f"plan_sha256: {sha256(PLAN)}",
        f"script_sha256: {sha256(Path(__file__))}",
        "gene_sets: " + "; ".join(f"{k}={len(v)}" for k, v in sets.items()),
    ]) + "\n", encoding="utf-8")

    print("\nVERDICTS (as pre-registered)")
    print(verdicts.to_string(index=False))
    print(f"\n[saved] {out}")


if __name__ == "__main__":
    main()
