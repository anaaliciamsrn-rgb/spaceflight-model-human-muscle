"""Test A: do the mouse axes track human muscle AGEING in a large cohort?

EXPLORATORY analysis (not part of Experiment A or Experiment B).

Motivation: the paper's independent validation has only 13 cases (power ~7 %).
GTEx v8 has hundreds of skeletal-muscle samples with age (~800 people). It is
not diagnosed sarcopenia (it is post-mortem ageing), but it is the same
underlying process, and the literature reports a mitochondrial decline with
age in GTEx.

PRE-REGISTERED prediction (written before running):
  If PC3/PC4/PC6 carry ageing/sarcopenic muscle biology, each person's score on
  those axes should change with age IN THE SAME DIRECTION in which sarcopenic
  subjects differ from controls in the Chinese cohort:
    "sarcopenia" direction = sign of (mean SA - mean C) in GSE111016.
  Criterion: age coefficient with p < 0.05 AND the same sign as sarcopenia,
  AND |t| above 95 % of the random axes (control).

Model per axis: score ~ age + sex + Hardy scale (categorical) + ischaemic
time + RIN (OLS; age = midpoint of the decade bracket).
Why the covariates: the manner of death (Hardy) and the time to collection
strongly change post-mortem muscle expression and correlate with age.

Controls:
  - positive: the OXPHOS score (PC3 leading-edge genes) should FALL with age
    (GTEx literature); if it does not, the pipeline is wrong.
  - null: 200 random axes (Gaussian vectors over genes), same model.

Axes tested: published PC1..PC7 (Q_mouse.csv) and LV1 (re-derived).

Inputs:
    RAW_DIR / "gtex" / "gene_reads_2017-06-05_v8_muscle_skeletal.gct.gz"
    RAW_DIR / "gtex" / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"
    RAW_DIR / "gtex" / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
    (cached after the first run in RAW_DIR / "gtex" / "gtex_muscle_z.pkl")
    EXPLORATORY_DIR / "gsea" / "gsea_all_results.csv" (from gsea_pc_interpretation.py)
    published Q_mouse, OSD-103 and GSE111016 (via transcomp_r)

Outputs:
    EXPLORATORY_DIR / "gtex_aging_test.csv"
    EXPLORATORY_DIR / "gtex_aging_random.csv"

How to run:
    python scripts/exploratory/gtex_aging_test.py
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

from transcomp_r.analysis.supervised import fit_supervised_mouse_axes
from transcomp_r.analysis.transcomp import load_published_mouse_loadings
from transcomp_r.data.human import load_binary_cohort
from transcomp_r.data.mouse import build_mouse_matrix_in_human_symbols
from transcomp_r.utils.paths import EXPLORATORY_DIR, RAW_DIR

GTEX_DIR = RAW_DIR / "gtex"
OUT = EXPLORATORY_DIR
CACHE = GTEX_DIR / "gtex_muscle_z.pkl"
GSEA_RESULTS = EXPLORATORY_DIR / "gsea" / "gsea_all_results.csv"
N_RANDOM = 200


def load_gtex() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Counts -> filter (>= 10 in >= 2) -> log2(x+1) -> per-gene z-score.

    Returns (samples x gene symbols, covariates).
    """
    if CACHE.exists():
        z, cov = pd.read_pickle(CACHE)
        return z, cov
    raw = pd.read_csv(GTEX_DIR / "gene_reads_2017-06-05_v8_muscle_skeletal.gct.gz", sep="\t", skiprows=2)
    raw = raw.drop(columns=[c for c in ("id", "Name") if c in raw.columns]).set_index("Description")
    raw.index = raw.index.str.upper()
    raw = raw.groupby(level=0).sum()
    raw = raw.loc[(raw >= 10).sum(axis=1) >= 2]
    log2 = np.log2(raw + 1)
    z = log2.sub(log2.mean(axis=1), axis=0).div(log2.std(axis=1, ddof=1), axis=0).dropna().T
    subjects = pd.read_csv(GTEX_DIR / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt",
                           sep="\t").set_index("SUBJID")
    attributes = pd.read_csv(GTEX_DIR / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t",
                             usecols=["SAMPID", "SMRIN", "SMTSISCH"]).set_index("SAMPID")
    cov = pd.DataFrame(index=z.index)
    subject_ids = ["-".join(s.split("-")[:2]) for s in z.index]
    cov["age"] = [int(subjects.loc[s, "AGE"].split("-")[0]) + 5 for s in subject_ids]
    cov["sex"] = [subjects.loc[s, "SEX"] for s in subject_ids]
    cov["hardy"] = [subjects.loc[s, "DTHHRDY"] for s in subject_ids]
    cov["rin"] = attributes.reindex(z.index)["SMRIN"].values
    cov["isch"] = attributes.reindex(z.index)["SMTSISCH"].values
    cov = cov.dropna()
    cov["hardy"] = cov["hardy"].astype(int).astype(str)
    z = z.loc[cov.index]
    pd.to_pickle((z, cov), CACHE)
    return z, cov


def age_effect(score: pd.Series, cov: pd.DataFrame) -> tuple[float, float, float]:
    """(beta, t, p) of age in OLS of the standardised score on age + covariates."""
    d = cov.copy()
    d["y"] = (score - score.mean()) / score.std()
    model = smf.ols("y ~ age + C(sex) + C(hardy) + isch + rin", data=d).fit()
    return float(model.params["age"]), float(model.tvalues["age"]), float(model.pvalues["age"])


def main() -> None:
    z, cov = load_gtex()
    print(f"GTEx muscle: {z.shape[0]} samples x {z.shape[1]} genes; "
          f"ages {cov.age.value_counts().sort_index().to_dict()}")

    q = load_published_mouse_loadings()
    mouse_x, mouse_g = build_mouse_matrix_in_human_symbols()
    lv1 = fit_supervised_mouse_axes(mouse_x, mouse_g, "Flight", 1)["LV1"]
    is_flight = (mouse_g.loc[mouse_x.index] == "Flight").values
    if (mouse_x.values[is_flight].mean(0) - mouse_x.values[~is_flight].mean(0)) @ lv1.values < 0:
        lv1 = -lv1
    axes = q.join(lv1, how="inner")
    genes = z.columns.intersection(axes.index)
    print(f"genes shared with the axes: {len(genes)}")

    # "Sarcopenia" direction in the Chinese cohort (same axes, same genes).
    cn, ycn = load_binary_cohort("GSE111016")
    gcn = cn.columns.intersection(axes.index)
    s_cn = cn[gcn] @ axes.loc[gcn]
    sarc_dir = np.sign(s_cn[ycn == "SA"].mean() - s_cn[ycn == "C"].mean())

    scores = z[genes] @ axes.loc[genes]

    # Positive control: OXPHOS.
    gsea = pd.read_csv(GSEA_RESULTS)
    lead = gsea[(gsea.PC == "PC3") & gsea.Term.str.contains("Oxidative", case=False)].sort_values("NES").iloc[-1]
    ox = [g for g in str(lead.Lead_genes).split(";") if g in z.columns]
    ox_score = z[ox].mean(axis=1)
    b, t, p = age_effect(ox_score, cov)
    print(f"\nPOSITIVE CONTROL -- OXPHOS ({len(ox)} genes) vs age: beta/year={b:+.4f} t={t:+.2f} p={p:.2e} "
          f"-> {'falls with age (OK)' if b < 0 and p < 0.05 else 'did NOT fall -- check the pipeline'}")

    rnd = []
    rng = np.random.default_rng(0)
    for i in range(N_RANDOM):
        w = pd.Series(rng.standard_normal(len(genes)), index=genes)
        rb, rt, rp = age_effect(z[genes] @ w, cov)
        rnd.append({"seed": i, "beta": rb, "t": rt, "p": rp})
    rnd = pd.DataFrame(rnd)
    abs_t = rnd.t.abs()

    rows = []
    for ax in axes.columns:
        b, t, p = age_effect(scores[ax], cov)
        pred = sarc_dir.get(ax, np.nan)
        rows.append({"axis": ax, "beta_age_sd_per_year": b, "t_age": t, "p_age": p,
                     "sarcopenia_direction_CN": pred,
                     "same_direction_as_sarcopenia": bool(np.sign(b) == pred) if ax != "LV1" else None,
                     "pct_random_abs_t_below": float((abs_t < abs(t)).mean())})
    # The OXPHOS row is first appended with the values of the last loop axis and
    # then overwritten just below with the OXPHOS values (as in the original script).
    rows.append({"axis": "OXPHOS_lead_genes", "beta_age_sd_per_year": b, "t_age": t, "p_age": p})
    df = pd.DataFrame(rows)
    b, t, p = age_effect(ox_score, cov)
    df.loc[df.axis == "OXPHOS_lead_genes", ["beta_age_sd_per_year", "t_age", "p_age"]] = [b, t, p]
    df.loc[df.axis == "OXPHOS_lead_genes", "pct_random_abs_t_below"] = float((abs_t < abs(t)).mean())

    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "gtex_aging_test.csv", index=False)
    rnd.to_csv(OUT / "gtex_aging_random.csv", index=False)
    print("\n", df.round(4).to_string(index=False))
    print(f"\nrandom axes: median |t| {abs_t.median():.2f}, 95th percentile = {abs_t.quantile(.95):.2f}; "
          f"fraction with p<0.05 = {(rnd.p < 0.05).mean():.2f}")


if __name__ == "__main__":
    main()
