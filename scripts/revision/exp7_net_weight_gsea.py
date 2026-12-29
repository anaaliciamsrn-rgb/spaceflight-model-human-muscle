"""Experiment 7 (added on 4 Dec 2026): biology of the frozen classifier as a whole.

Exploratory. PC3, PC4 and PC6 are correlated in Singapore, so the content of each component alone
does not describe what the classifier applies to a new person. The frozen model is

    logit p = b0 + sum_k beta_k (S_k - mu_k) / sigma_k,   S_k = sum_j x_j q_jk,

with beta_k, mu_k, sigma_k fitted in Singapore (StandardScaler + LogisticRegression, exactly as
transcomp_r.analysis.statistics.transfer_scores). It is therefore linear in the z-scored genes x_j
with one net weight per gene,

    w_j = sum_k beta_k q_jk / sigma_k.

Steps:
  1. fit the model as in the main analysis and derive w;
  2. verify that X w reproduces the model's logit in every evaluation cohort (up to a constant);
  3. pre-ranked GSEA of w (Hallmark 2020 and KEGG 2021 Human, same settings as the per-component GSEA);
  4. correlate w with the mean case-minus-control difference of each gene in each category
     (Spearman, over genes present in all cohorts of that category).
"""

from __future__ import annotations

import gseapy as gp
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

from common import OUT, PCS, TRAIN, load
import translator_arena as arena
from transcomp_r.analysis.statistics import transfer_scores
from transcomp_r.analysis.transcomp import load_published_mouse_loadings

RESULTS = OUT / "exp7_net_weight_gsea"
LIBRARIES = {"Hallmark": "MSigDB_Hallmark_2020", "KEGG": "KEGG_2021_Human"}


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    cohorts, category = load()
    q = load_published_mouse_loadings()[PCS]

    # 1. Frozen model, fitted exactly as in transfer_scores.
    train_expression, train_labels = cohorts[TRAIN]
    train_scores = arena.project(train_expression, q)
    scaler = StandardScaler().fit(train_scores[PCS])
    model = LogisticRegression(C=1e6, max_iter=10_000).fit(scaler.transform(train_scores[PCS]),
                                                           (train_labels == "SA").astype(int))
    beta, sigma = model.coef_[0], scaler.scale_
    w = (q.values * (beta / sigma)).sum(axis=1)
    weights = pd.Series(w, index=q.index, name="net_weight")
    weights.sort_values(ascending=False).to_csv(RESULTS / "net_weights.csv")

    lines = [f"beta (standardized): {dict(zip(PCS, np.round(beta, 3)))}",
             f"intercept: {model.intercept_[0]:.3f}",
             f"sigma of training scores (ddof=0, as StandardScaler): {dict(zip(PCS, np.round(sigma, 1)))}"]

    # 2. Verification: X w + c equals the model's logit in every evaluation cohort.
    worst = 0.0
    for d, (expression, _) in cohorts.items():
        if d == TRAIN:
            continue
        p = transfer_scores(train_scores, train_labels, arena.project(expression, q), PCS)
        logit = np.log(p / (1 - p))
        genes = expression.columns.intersection(weights.index)
        xw = expression[genes].values @ weights[genes].values
        resid = (logit - xw) - (logit - xw).mean()
        worst = max(worst, float(np.abs(resid).max()))
    lines.append(f"verification: max |logit - (Xw + c)| over 31 evaluation cohorts = {worst:.2e}")

    # 3. Pre-ranked GSEA on the net weights.
    ranking = weights.sort_values(ascending=False)
    ranking = ranking[~ranking.index.duplicated(keep="first")]
    frames = []
    for label, library in LIBRARIES.items():
        res = gp.prerank(rnk=ranking, gene_sets=library, permutation_num=1000, min_size=5, max_size=500,
                         seed=42, threads=4, outdir=None, verbose=False)
        df = res.res2d.copy()
        for col in ("NES", "FDR q-val", "NOM p-val"):
            df[col] = pd.to_numeric(df[col], errors="coerce")
        df["library"] = label
        frames.append(df)
    gsea = pd.concat(frames, ignore_index=True).sort_values("NES", ascending=False)
    gsea.to_csv(RESULTS / "gsea_net_weights.csv", index=False)
    sig = gsea[gsea["FDR q-val"] < 0.05]
    for label in LIBRARIES:
        s = sig[sig.library == label]
        lines.append(f"{label}: {len(s)} terms with FDR < 0.05 "
                     f"({(s.NES > 0).sum()} higher-risk side, {(s.NES < 0).sum()} lower-risk side)")
        for _, r in s.head(5).iterrows():
            lines.append(f"   + {r.Term}: NES {r.NES:+.2f}, FDR {r['FDR q-val']:.3f}")
        for _, r in s.tail(5).iloc[::-1].iterrows():
            lines.append(f"   - {r.Term}: NES {r.NES:+.2f}, FDR {r['FDR q-val']:.3f}")

    # 4. Agreement of w with the case-minus-control difference of each category.
    rows = []
    table = pd.read_csv(arena.PROJECT_ROOT / "results" / "transfer_panel" / "table1_datasets.csv")
    cat = table.set_index("dataset_id")["category"]
    for c in sorted(cat.unique()):
        members = [d for d in cat.index[cat == c] if d != TRAIN and d in cohorts]
        diffs = []
        for d in members:
            x, y = cohorts[d]
            diffs.append(x[y == "SA"].mean() - x[y == "C"].mean())
        mean_diff = pd.concat(diffs, axis=1).dropna().mean(axis=1)
        genes = mean_diff.index.intersection(weights.index)
        rho, p = stats.spearmanr(weights[genes], mean_diff[genes])
        rows.append({"category": c, "cohorts": len(members), "genes": len(genes), "spearman_rho": rho, "p": p})
    agreement = pd.DataFrame(rows).sort_values("spearman_rho", ascending=False)
    agreement.to_csv(RESULTS / "weight_vs_category_difference.csv", index=False)
    lines.append("Spearman correlation of net weights with mean case-minus-control difference:")
    lines += [f"   {r.category}: rho {r.spearman_rho:+.3f} ({r.cohorts} cohorts, {r.genes} genes)"
              for _, r in agreement.iterrows()]

    text = "\n".join(lines)
    (RESULTS / "summary.txt").write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
