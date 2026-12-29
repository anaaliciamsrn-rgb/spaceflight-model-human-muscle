"""Does the TransComp-R result depend on the mouse dataset used as reference?

EXPLORATORY analysis (not part of Experiment A or Experiment B).

The paper uses a single dataset (OSD-103, quadriceps, mission RR-1). Here the
whole pipeline is rerun with each NASA OSDR spaceflight MUSCLE dataset as the
reference:
  - same preprocessing (filter >= 10 reads in >= 2 samples, log2(x+1),
    per-gene z-score within the dataset, 1:1 orthologs -> human symbols)
  - PCA in the authors' code convention (transposed), 80 % variance rule
  - projection of the human cohorts
Metrics per reference:
  M1. nested AUC in the Chinese cohort (same nested_cv_auc function)
  M2. transfer AUC: LASSO + logistic fitted on the Chinese cohort only,
      evaluated on the 55 validation subjects (GSE111006 + GSE111010)
  M3. "paper style": LASSO (20x5) + GLM on the full Chinese cohort; how many
      PCs come out with p < 0.05 (what the paper reports)
  M4. do the selected PCs separate Flight from Ground in the mice THEMSELVES?
  M5. similarity of the space to that of OSD-103 (mean cosine of the
      principal angles between the two 7-dimensional subspaces)
Control: 30 sets of RANDOM axes (7 Gaussian vectors over genes), evaluated
the same way. A reference only "works" if it beats them.

Inputs:
    RAW_DIR / "osdr_multitissue" / "<OSD-xxx>_counts.csv", "<OSD-xxx>_samples.csv"
        (from download_osdr_multitissue.py)
    human cohorts GSE111016, GSE111006, GSE111010 (via transcomp_r)

Outputs:
    EXPLORATORY_DIR / "reference_sensitivity.csv"
    EXPLORATORY_DIR / "reference_sensitivity_random.csv"

How to run (slow: nested CV for 11 references plus 30 random axis sets):
    python scripts/exploratory/reference_sensitivity.py
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

from transcomp_r.analysis.nested_cv import nested_cv_auc
from transcomp_r.analysis.selection import glm_significance, lasso_logistic_selection
from transcomp_r.analysis.transcomp import fit_reference_pca_authors_convention
from transcomp_r.data.human import load_binary_cohort
from transcomp_r.data.mouse import preprocess_mouse_counts, to_human_symbols
from transcomp_r.utils.paths import EXPLORATORY_DIR, RAW_DIR

DATA_DIR = RAW_DIR / "osdr_multitissue"
OUT = EXPLORATORY_DIR
MUSCLES = [
    ("OSD-103", "quadriceps", "RR-1"), ("OSD-326", "quadriceps", "?"), ("OSD-666", "quadriceps", "?"),
    ("OSD-101", "gastrocnemius", "RR-1"), ("OSD-419", "gastrocnemius", "RR-1"),
    ("OSD-104", "soleus", "RR-1"), ("OSD-770", "soleus", "RR-23"),
    ("OSD-105", "tibialis anterior", "RR-1"), ("OSD-576", "tibialis anterior", "RR-23"),
    ("OSD-99", "EDL", "RR-1"), ("OSD-665", "EDL", "?"),
]
VALIDATION_COHORTS = ["GSE111006", "GSE111010"]
N_RANDOM = 30


def load_reference(acc: str) -> tuple[pd.DataFrame, np.ndarray]:
    """Preprocessed reference in human symbols and a boolean Flight mask."""
    counts = pd.read_csv(DATA_DIR / f"{acc}_counts.csv", index_col=0)
    samples = pd.read_csv(DATA_DIR / f"{acc}_samples.csv", index_col=0)
    condition = samples["condition"].astype(str)
    flight = condition.str.contains("Space.Flight|Spaceflight", regex=True)
    ground = condition.str.contains("Ground", regex=True) & ~flight
    keep = flight | ground
    extra = condition.str.replace("Space.Flight|Ground.Control", "", regex=True).str.strip(". ")
    if extra[keep].nunique() > 1:
        keep = keep & (extra == extra[keep].value_counts().idxmax())
    columns = [c for c in counts.columns if c in samples.index[keep]]
    counts = counts.loc[counts.index.str.startswith("ENSMUSG"), columns]
    usable = to_human_symbols(preprocess_mouse_counts(counts.T))
    return usable, flight.loc[usable.index].values


def project(expr: pd.DataFrame, q: pd.DataFrame) -> pd.DataFrame:
    genes = expr.columns.intersection(q.index)
    return expr[genes] @ q.loc[genes]


def transfer_auc(train: pd.DataFrame, y_train: pd.Series, test: pd.DataFrame, y_test: pd.Series) -> float:
    """AUC on `test` of LASSO-selected components + logistic model fitted on `train`."""
    selected = lasso_logistic_selection(train, y_train).selected_pcs or list(train.columns)
    scaler = StandardScaler().fit(train[selected])
    clf = LogisticRegression(max_iter=10_000).fit(scaler.transform(train[selected]), (y_train == "SA").astype(int))
    return roc_auc_score((y_test == "SA").astype(int), clf.predict_proba(scaler.transform(test[selected]))[:, 1])


def evaluate(q: pd.DataFrame, cn: pd.DataFrame, ycn: pd.Series, val: pd.DataFrame, yval: pd.Series) -> dict:
    """Metrics M1-M3 for one set of axes `q`."""
    s_cn, s_val = project(cn, q), project(val, q)
    nested = nested_cv_auc(s_cn, ycn).auc_nested
    t_auc = transfer_auc(s_cn, ycn, s_val, yval)
    selected = lasso_logistic_selection(s_cn, ycn).selected_pcs
    significant = []
    if selected:
        glm = glm_significance(s_cn, ycn, selected)
        significant = list(glm.index[glm["p_value"] < 0.05])
    return {"auc_nested_cn": nested, "auc_transfer_val": t_auc,
            "lasso_selected": ",".join(selected), "glm_significant": ",".join(significant),
            "n_glm_sig": len(significant)}


def subspace_similarity(qa: pd.DataFrame, qb: pd.DataFrame) -> float:
    """Mean cosine of the principal angles between two subspaces on shared genes."""
    genes = qa.index.intersection(qb.index)
    a, _ = np.linalg.qr(qa.loc[genes].values)
    b, _ = np.linalg.qr(qb.loc[genes].values)
    return float(np.linalg.svd(a.T @ b, compute_uv=False).mean())


def main() -> None:
    cn, ycn = load_binary_cohort("GSE111016")
    parts = [load_binary_cohort(acc) for acc in VALIDATION_COHORTS]
    val = pd.concat([p[0] for p in parts]).dropna(axis=1)
    yval = pd.concat([p[1] for p in parts])
    print(f"Chinese {cn.shape} {ycn.value_counts().to_dict()}; validation {val.shape} {yval.value_counts().to_dict()}")

    rows, spaces = [], {}
    for acc, tissue, mission in MUSCLES:
        try:
            x, flight = load_reference(acc)
        except Exception as e:  # noqa: BLE001
            print(f"{acc}: error {e}")
            continue
        genes = x.columns.intersection(cn.columns).intersection(val.columns)
        x = x[genes]
        q, _, n = fit_reference_pca_authors_convention(x, 0.80)
        spaces[acc] = q
        r = {"accession": acc, "muscle": tissue, "mission": mission,
             "n_flight": int(flight.sum()), "n_ground": int((~flight).sum()), "genes": len(genes), "n_pcs": n}
        r.update(evaluate(q, cn[genes], ycn, val[genes], yval))
        # M4: do the chosen PCs separate Flight from Ground in the mice themselves?
        xc = x.sub(x.mean(axis=1), axis=0)
        qu = q / np.linalg.norm(q.values, axis=0)
        s = xc @ qu
        ps = {pc: ttest_ind(s.loc[flight, pc], s.loc[~flight, pc]).pvalue for pc in q.columns}
        chosen = [p for p in r["lasso_selected"].split(",") if p]
        r["chosen_pcs_flight_p"] = ";".join(f"{p}:{ps[p]:.3f}" for p in chosen)
        r["n_chosen_sep_flight"] = sum(ps[p] < 0.05 for p in chosen)
        r["n_pcs_sep_flight"] = sum(v < 0.05 for v in ps.values())
        rows.append(r)
        print(f"{acc:8s} {tissue:17s} {r['n_flight']}v{r['n_ground']} PCs={n}  nested={r['auc_nested_cn']:.3f}  "
              f"transfer={r['auc_transfer_val']:.3f}  LASSO=[{r['lasso_selected']}]  "
              f"GLM p<.05=[{r['glm_significant']}]  "
              f"chosen PCs separating flight: {r['n_chosen_sep_flight']}/{len(chosen)}")

    df = pd.DataFrame(rows)
    if "OSD-103" in spaces:
        df["similarity_to_OSD103"] = [subspace_similarity(spaces[a], spaces["OSD-103"]) for a in df.accession]

    # Control: random axes.
    genes = cn.columns.intersection(val.columns)
    rnd = []
    for s in range(N_RANDOM):
        q = pd.DataFrame(np.random.default_rng(s).standard_normal((len(genes), 7)), index=genes,
                         columns=[f"PC{i + 1}" for i in range(7)])
        r = evaluate(q, cn[genes], ycn, val[genes], yval)
        r["seed"] = s
        rnd.append(r)
        print(f"  random {s:2d}: nested={r['auc_nested_cn']:.3f} transfer={r['auc_transfer_val']:.3f} "
              f"GLM sig={r['n_glm_sig']}")
    rnd = pd.DataFrame(rnd)

    for m in ("auc_nested_cn", "auc_transfer_val"):
        df[f"pct_random_below_{m}"] = [(rnd[m] < v).mean() for v in df[m]]

    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "reference_sensitivity.csv", index=False)
    rnd.to_csv(OUT / "reference_sensitivity_random.csv", index=False)
    print("\nSUMMARY")
    cols = ["accession", "muscle", "n_pcs", "auc_nested_cn", "auc_transfer_val", "n_glm_sig", "glm_significant",
            "n_chosen_sep_flight", "similarity_to_OSD103", "pct_random_below_auc_nested_cn",
            "pct_random_below_auc_transfer_val"]
    print(df[[c for c in cols if c in df]].round(3).to_string(index=False))
    for m in ("auc_nested_cn", "auc_transfer_val", "n_glm_sig"):
        print(f"random {m}: mean {rnd[m].mean():.3f}  [5%={rnd[m].quantile(.05):.3f}, 95%={rnd[m].quantile(.95):.3f}]")
    print(f"random: fraction with >=1 significant PC in the GLM = {(rnd.n_glm_sig > 0).mean():.2f}")


if __name__ == "__main__":
    main()
