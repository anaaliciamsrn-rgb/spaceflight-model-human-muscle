"""Post-hoc audit of the translator arena (exploratory; written after the arena results were seen).

Answers three review questions about scripts/preregistered/translator_arena.py:

1. Which cohorts entered, with category, size, assay and platform (31 evaluation
   cohorts + GSE111016 as the training cohort = the 32 of the transfer panel).
2. Are any participants or samples repeated across cohorts?
   (a) identical GEO sample IDs across cohorts;
   (b) near-identical expression profiles: within each platform, genes are
       centred on the pooled mean of all samples of that platform and samples of
       different cohorts are correlated; r > 0.90 flags a likely duplicate.
3. How uncertain are the arena comparisons?
   Stratified bootstrap of samples within every cohort (cases and controls
   resampled separately, 1000 draws, seed 2026). For every draw the overall
   score (mean of category medians) is recomputed for T0, T1, T6, T7 and the 500
   T5 random draws, giving CIs for the paired differences and for T0's
   percentile in the random null.

Outputs: results/preregistered/translator_arena/audit/
Run:     python scripts/exploratory/arena_audit.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.decomposition import PCA

from transcomp_r.analysis.statistics import transfer_scores
from transcomp_r.analysis.transcomp import load_published_mouse_loadings
from transcomp_r.utils.paths import PREREGISTERED_DIR, PROJECT_ROOT, RAW_DIR, ensure_dir

sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "preregistered"))
import translator_arena as arena  # noqa: E402

OUT = PREREGISTERED_DIR / "translator_arena" / "audit"
N_BOOT = 1000
DUPLICATE_R = 0.90


def cohort_table(cohorts: dict, category: pd.Series) -> pd.DataFrame:
    table1 = pd.read_csv(PROJECT_ROOT / "results" / "transfer_panel" / "table1_datasets.csv").set_index("dataset_id")
    rows = []
    for dataset_id, (expression, labels) in cohorts.items():
        rows.append({"dataset_id": dataset_id,
                     "role": "training" if dataset_id == arena.TRAIN_ID else "evaluation",
                     "category": category.get(dataset_id, table1.loc[dataset_id, "category"]),
                     "n_case": int(labels.eq("SA").sum()), "n_control": int(labels.eq("C").sum()),
                     "n_genes_after_filter": expression.shape[1],
                     **{c: table1.loc[dataset_id, c] for c in table1.columns
                        if c in ("assay", "platform", "contrast", "sex", "muscle")}})
    return pd.DataFrame(rows)


def raw_panel_expression() -> dict[str, tuple[str, pd.DataFrame]]:
    """Unscaled expression (genes x samples) and platform for every panel cohort."""
    out = {}
    for directory in sorted(p for p in arena.PANEL_DIR.iterdir() if (p / "meta.json").exists()):
        meta = json.loads((directory / "meta.json").read_text(encoding="utf-8"))
        expression = pd.read_csv(directory / "expression.csv.gz", index_col=0)
        expression.index = expression.index.astype(str).str.upper()
        expression = expression.groupby(level=0).mean()
        if meta["assay"] == "rnaseq_counts":
            expression = np.log2(expression / expression.sum() * 1e6 + 1)
            platform = "rnaseq"
        else:
            platform = str(meta.get("platform", "unknown"))
        out[meta["dataset_id"]] = (platform, expression)
    return out


def duplicate_check(cohorts: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    ids = pd.Series({s: d for d, (e, _) in cohorts.items() for s in e.index})
    counts = pd.Series([s for d, (e, _) in cohorts.items() for s in e.index]).value_counts()
    shared_ids = counts[counts > 1]
    shared = pd.DataFrame({"sample_id": shared_ids.index,
                           "cohorts": [", ".join(d for d, (e, _) in cohorts.items() if s in e.index)
                                       for s in shared_ids.index]})
    del ids

    raw = raw_panel_expression()
    flags, summary = [], []
    by_platform: dict[str, list[str]] = {}
    for dataset_id, (platform, _) in raw.items():
        by_platform.setdefault(platform, []).append(dataset_id)
    for platform, members in by_platform.items():
        if len(members) < 2:
            continue
        genes = set.intersection(*(set(raw[d][1].index) for d in members))
        genes = sorted(genes)
        frames = [raw[d][1].loc[genes] for d in members]
        pooled = pd.concat(frames, axis=1)
        pooled = pooled.loc[pooled.var(axis=1) > 0]
        centred = pooled.sub(pooled.mean(axis=1), axis=0)
        r = np.corrcoef(centred.T.values)
        owner = np.concatenate([[d] * f.shape[1] for d, f in zip(members, frames)])
        names = pooled.columns.to_numpy()
        between = owner[:, None] != owner[None, :]
        values = r[between]
        summary.append({"platform": platform, "cohorts": ", ".join(members), "n_genes": len(pooled),
                        "max_between_cohort_r": float(values.max()),
                        "p99_between_cohort_r": float(np.percentile(values, 99))})
        for i, j in zip(*np.where(np.triu(between & (r > DUPLICATE_R), 1))):
            flags.append({"platform": platform, "sample_a": names[i], "cohort_a": owner[i],
                          "sample_b": names[j], "cohort_b": owner[j], "r": float(r[i, j])})
    return shared, pd.DataFrame(summary).assign(n_flagged=len(flags)), pd.DataFrame(flags)


def fast_auc(scores: np.ndarray, y: np.ndarray) -> np.ndarray:
    """AUC of each row of scores (translators x samples) against binary y."""
    ranks = rankdata(scores, axis=1)
    n1, n0 = y.sum(), len(y) - y.sum()
    return (ranks[:, y == 1].sum(axis=1) - n1 * (n1 + 1) / 2) / (n1 * n0)


def main() -> None:
    out = ensure_dir(OUT)
    rng = np.random.default_rng(arena.SEED)
    cohorts, category_all = arena.load_cohorts()
    evaluation = [c for c in cohorts if c != arena.TRAIN_ID]
    category = category_all.reindex(evaluation)

    table = cohort_table(cohorts, category_all)
    table.to_csv(out / "cohorts.csv", index=False)
    print(table[["dataset_id", "role", "category", "n_case", "n_control"]].to_string(index=False))

    shared, platform_summary, flags = duplicate_check(cohorts)
    shared.to_csv(out / "shared_sample_ids.csv", index=False)
    platform_summary.to_csv(out / "duplicate_check_by_platform.csv", index=False)
    flags.to_csv(out / "duplicate_flags.csv", index=False)
    print(f"\nshared sample IDs: {len(shared)}; profile pairs r > {DUPLICATE_R}: {len(flags)}")
    print(platform_summary.round(3).to_string(index=False))
    if len(flags):
        print(flags.groupby(["cohort_a", "cohort_b"]).size().to_string())

    # Per-sample scores for the translators compared in P1 and P4 (same construction as the arena).
    q = load_published_mouse_loadings()
    random_sets = arena.random_axes(rng, q.index)  # first use of rng: identical draws to the arena
    train_expression, train_labels = cohorts[arena.TRAIN_ID]
    pca = PCA(n_components=7, random_state=0).fit(train_expression.values)
    named = {"T0": q[["PC3", "PC4", "PC6"]], "T1": q,
             "T6": pd.DataFrame(pca.components_.T, index=train_expression.columns,
                                columns=[f"H{i + 1}" for i in range(7)])}
    age = arena.gtex_age_vector()
    scores, labels = {}, {}
    for dataset_id in evaluation:
        expression, y = cohorts[dataset_id]
        rows = []
        for axes in list(named.values()) + random_sets:
            rows.append(transfer_scores(arena.project(train_expression, axes), train_labels,
                                        arena.project(expression, axes), list(axes.columns)))
        genes = expression.columns.intersection(age.index)
        rows.insert(3, expression[genes].values @ age.reindex(genes).values)
        scores[dataset_id] = np.vstack(rows)  # T0, T1, T6, T7, R1..R500
        labels[dataset_id] = (y == "SA").astype(int).to_numpy()
    names = ["T0", "T1", "T6", "T7"]

    categories = category.unique()
    def overall_matrix(aucs: dict[str, np.ndarray]) -> np.ndarray:
        frame = pd.DataFrame(aucs)  # translators x cohorts
        return np.mean([frame[category[category == c].index].median(axis=1).to_numpy() for c in categories], axis=0)

    point = overall_matrix({d: fast_auc(scores[d], labels[d]) for d in evaluation})
    boot = []
    for _ in range(N_BOOT):
        aucs = {}
        for d in evaluation:
            y = labels[d]
            idx = np.concatenate([rng.choice(np.where(y == k)[0], (y == k).sum()) for k in (0, 1)])
            aucs[d] = fast_auc(scores[d][:, idx], y[idx])
        boot.append(overall_matrix(aucs))
    boot = np.array(boot)

    def ci(values: np.ndarray) -> tuple[float, float]:
        return float(np.percentile(values, 2.5)), float(np.percentile(values, 97.5))

    rows = []
    for i, n in enumerate(names):
        rows.append({"quantity": f"{n} overall", "estimate": point[i], **dict(zip(("ci_low", "ci_high"), ci(boot[:, i])))})
    null_point, null_boot = point[4:], boot[:, 4:]
    rows.append({"quantity": "T5 null mean overall", "estimate": null_point.mean(),
                 **dict(zip(("ci_low", "ci_high"), ci(null_boot.mean(axis=1))))})
    for a, b in (("T0", "T6"), ("T1", "T6"), ("T0", "T7"), ("T1", "T7"), ("T0", "T1")):
        i, j = names.index(a), names.index(b)
        diff = boot[:, i] - boot[:, j]
        rows.append({"quantity": f"{a} - {b}", "estimate": point[i] - point[j],
                     **dict(zip(("ci_low", "ci_high"), ci(diff))), "share_boot_gt0": float((diff > 0).mean())})
    diff = boot[:, 0] - null_boot.mean(axis=1)
    rows.append({"quantity": "T0 - T5 null mean", "estimate": point[0] - null_point.mean(),
                 **dict(zip(("ci_low", "ci_high"), ci(diff))), "share_boot_gt0": float((diff > 0).mean())})
    percentile = (null_boot < boot[:, [0]]).mean(axis=1) * 100
    rows.append({"quantity": "T0 percentile in T5 null", "estimate": float((null_point < point[0]).mean() * 100),
                 **dict(zip(("ci_low", "ci_high"), ci(percentile))),
                 "share_boot_gt0": float((percentile > 95).mean())})
    result = pd.DataFrame(rows)
    result.to_csv(out / "bootstrap_uncertainty.csv", index=False)
    print("\n" + result.round(3).to_string(index=False))
    print("(share_boot_gt0 for the percentile row = share of draws with T0 above the 95th percentile)")

    # Leave-one-cohort-out sensitivity of the headline numbers.
    full = {d: fast_auc(scores[d], labels[d]) for d in evaluation}
    loo = []
    for left in evaluation:
        keep = [d for d in evaluation if d != left]
        cat = category.reindex(keep)
        frame = pd.DataFrame({d: full[d] for d in keep})
        o = np.mean([frame[cat[cat == c].index].median(axis=1).to_numpy() for c in cat.unique()], axis=0)
        loo.append({"left_out": left, "T0": o[0], "T6": o[2], "T7": o[3], "null_mean": o[4:].mean(),
                    "T0_percentile": float((o[4:] < o[0]).mean() * 100)})
    loo = pd.DataFrame(loo)
    loo.to_csv(out / "leave_one_cohort_out.csv", index=False)
    print(f"\nLOO T0 percentile range: {loo['T0_percentile'].min():.1f}-{loo['T0_percentile'].max():.1f}; "
          f"T0-T6 range: {(loo['T0'] - loo['T6']).min():.3f} to {(loo['T0'] - loo['T6']).max():.3f}")


if __name__ == "__main__":
    main()
