"""Pre-registered test of PC2 in an independent cohort (GSE144304).

Implements exactly the plan in docs/preregistration_pc2_GSE144304.md, which
was written before the expression data were downloaded. Records the SHA-256
of the plan and of this script next to the results.

Inputs:  data/raw/prereg_GSE144304/ (series matrix + GSE144304_JoinedCounts.txt.gz),
         data/raw/human_ensembl_to_symbol.csv, published Q_mouse
Outputs: results/preregistered/pc2_GSE144304/
Run:     python scripts/preregistered/pc2_preregistered_test.py
"""

from __future__ import annotations

import hashlib
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

from transcomp_r.analysis.selection import glm_significance
from transcomp_r.analysis.statistics import hedges_g, hedges_g_ci
from transcomp_r.analysis.transcomp import load_published_mouse_loadings
from transcomp_r.data.geo import read_series_matrix_characteristics
from transcomp_r.data.preprocessing import collapse_duplicate_symbols, filter_log_zscore_genes_by_samples
from transcomp_r.utils.paths import PREREGISTERED_DIR, PROJECT_ROOT, RAW_DIR, ensure_dir

DATA = RAW_DIR / "prereg_GSE144304"
COUNTS_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144304/suppl/GSE144304_JoinedCounts.txt.gz"
PLAN = PROJECT_ROOT / "docs" / "preregistration_pc2_GSE144304.md"
OUT = PREREGISTERED_DIR / "pc2_GSE144304"


def sha256(path: Path) -> str:
    """Hex SHA-256 of a file's bytes; used to fingerprint the plan, this script and the counts in run_info.txt."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_data() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Counts (genes x samples, symbols) and metadata of the 54 old participants."""
    counts_path = DATA / "GSE144304_JoinedCounts.txt.gz"
    if not counts_path.exists():
        with urllib.request.urlopen(COUNTS_URL, timeout=300) as response:
            counts_path.write_bytes(response.read())
    meta = read_series_matrix_characteristics(DATA / "GSE144304_series_matrix.txt.gz")
    meta = meta[meta["group"].isin(["Frail", "Fit"])].copy()          # young removed first
    counts = pd.read_csv(counts_path, sep="\t", index_col=0)
    counts = counts[~counts.index.astype(str).str.startswith("__")]   # htseq summary rows
    return counts, meta


def match_columns(counts: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    """Return counts with columns renamed to GSM ids, keeping only the 54 old samples."""
    mapping = {}
    for gsm, title in zip(meta["gsm"], meta["title"]):
        sample = title.split("_")[0]  # e.g. "s301"
        hits = [c for c in counts.columns if c == sample or c.startswith(sample + "_") or c.split("_")[0] == sample
                or c.lstrip("sS") == sample.lstrip("sS")]
        if len(hits) != 1:
            raise ValueError(f"Cannot match {title!r} to a count column (candidates: {hits})")
        mapping[hits[0]] = gsm
    return counts[list(mapping)].rename(columns=mapping)


def main() -> None:
    """Preprocess GSE144304, project onto published Q_mouse, run the primary PC2 test and S2-S4, write results to OUT.

    Primary test and secondary analyses are the ones fixed in the pre-registration; nothing here is exploratory.
    """
    out = ensure_dir(OUT)
    counts, meta = load_data()
    counts = match_columns(counts, meta)

    # Ensembl (version removed) -> symbol, as stated in the plan.
    annotation = pd.read_csv(RAW_DIR / "human_ensembl_to_symbol.csv").drop_duplicates("ensembl")
    symbol = annotation.set_index("ensembl")["symbol"].str.upper()
    counts.index = counts.index.astype(str).str.split(".").str[0]
    counts = counts[counts.index.isin(symbol.index)]
    counts.index = symbol.loc[counts.index].values
    expression = collapse_duplicate_symbols(filter_log_zscore_genes_by_samples(counts)).T

    q_mouse = load_published_mouse_loadings()
    genes = expression.columns.intersection(q_mouse.index)
    scores = pd.DataFrame(expression[genes].values @ q_mouse.loc[genes].values,
                          index=expression.index, columns=q_mouse.columns)
    meta = meta.set_index("gsm").loc[scores.index]
    frail = (meta["group"] == "Frail").values
    labels = pd.Series(np.where(frail, "SA", "C"), index=scores.index)  # "SA" = case label used by the package

    # Primary test (pre-registered): one-sided Wald test that the PC2 coefficient is negative (frail lower), alpha 0.05.
    pc2 = (scores["PC2"] - scores["PC2"].mean()) / scores["PC2"].std(ddof=1)
    design = pd.DataFrame({"pc2": pc2, "age": meta["age"].astype(float),
                           "male": (meta["gender"] == "Male").astype(float)})
    fit = sm.Logit(frail.astype(float), sm.add_constant(design)).fit(disp=0)
    coef, se = float(fit.params["pc2"]), float(fit.bse["pc2"])
    p_one_sided = float(stats.norm.cdf(coef / se))
    g = hedges_g(scores.loc[frail, "PC2"].values, scores.loc[~frail, "PC2"].values)
    g_low, g_high = hedges_g_ci(g, int(frail.sum()), int((~frail).sum()))
    primary = pd.DataFrame([{
        "test": "logistic frail ~ PC2(std) + age + sex", "coef_pc2": coef, "std_err": se,
        "odds_ratio_per_sd": np.exp(coef), "p_one_sided_negative": p_one_sided,
        "success_preregistered": bool(coef < 0 and p_one_sided < 0.05),
        "hedges_g_frail_minus_fit": g, "g_ci_low": g_low, "g_ci_high": g_high,
        "mannwhitney_p_two_sided": stats.mannwhitneyu(scores.loc[frail, "PC2"], scores.loc[~frail, "PC2"]).pvalue,
        "n_frail": int(frail.sum()), "n_fit": int((~frail).sum()), "genes_shared": len(genes),
    }])

    # S2: correlations with physical performance (old participants).
    rows = []
    for measure, predicted in (("sppb", "+"), ("meangrip", "+"), ("walktime", "-")):
        values = pd.to_numeric(meta[measure], errors="coerce")
        ok = values.notna()
        rho, p = stats.spearmanr(scores.loc[ok, "PC2"], values[ok])
        rows.append({"measure": measure, "predicted_sign": predicted, "spearman_rho": rho, "p_two_sided": p,
                     "sign_as_predicted": bool(np.sign(rho) == (1 if predicted == "+" else -1)), "n": int(ok.sum())})
    correlations = pd.DataFrame(rows)
    # Holm correction across the three correlations, as the plan specifies for S2.
    order = np.argsort(correlations["p_two_sided"].values)
    holm = np.empty(len(order))
    running = 0.0
    for rank, index in enumerate(order):
        running = max(running, min(1.0, (len(order) - rank) * correlations["p_two_sided"].values[index]))
        holm[index] = running
    correlations["p_holm"] = holm

    # S3: sex-stratified effect; S4: paper's fixed model.
    by_sex = []
    for sex in ("Male", "Female"):
        mask = (meta["gender"] == sex).values
        g_s = hedges_g(scores.loc[mask & frail, "PC2"].values, scores.loc[mask & ~frail, "PC2"].values)
        by_sex.append({"sex": sex, "hedges_g_frail_minus_fit": g_s,
                       "n_frail": int((mask & frail).sum()), "n_fit": int((mask & ~frail).sum())})
    paper_model = glm_significance(scores, labels, ["PC3", "PC4", "PC6"])

    primary.to_csv(out / "primary.csv", index=False)
    correlations.to_csv(out / "s2_performance_correlations.csv", index=False)
    pd.DataFrame(by_sex).to_csv(out / "s3_by_sex.csv", index=False)
    paper_model.to_csv(out / "s4_paper_model_pc3_pc4_pc6.csv")
    scores.assign(group=meta["group"], sex=meta["gender"]).to_csv(out / "scores.csv")
    (out / "run_info.txt").write_text("\n".join([
        f"run_utc: {datetime.now(timezone.utc).isoformat(timespec='seconds')}",
        f"plan_sha256: {sha256(PLAN)}",
        f"script_sha256: {sha256(Path(__file__))}",
        f"counts_sha256: {sha256(DATA / 'GSE144304_JoinedCounts.txt.gz')}",
    ]) + "\n", encoding="utf-8")

    pd.set_option("display.width", 200)
    print("PRIMARY\n", primary.round(4).T.to_string())
    print("\nS2 performance correlations\n", correlations.round(4).to_string(index=False))
    print("\nS3 by sex\n", pd.DataFrame(by_sex).round(3).to_string(index=False))
    print("\nS4 paper model\n", paper_model[["coef", "p_value", "n_case", "n_control"]].round(4).to_string())


if __name__ == "__main__":
    main()
