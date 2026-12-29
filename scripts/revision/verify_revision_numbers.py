"""Recompute every number added by the revision from results/revision/ and check it appears in main.tex.

Run: python scripts/revision/verify_revision_numbers.py path/to/main.tex
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[2] / "results"
V = R / "revision"
tex = Path(sys.argv[1]).read_text(encoding="utf8")
tex = re.sub(r"(?m)^\s*%.*$", "", tex)
DS = {k: n for k, n, a in re.findall(r"\\defds\{(\w+)\}\{([^}]+)\}\{([^}]+)\}", tex)}
tex = re.sub(r"\\ds\{(\w+)\}", lambda m: DS[m[1]], tex)
bad = 0


def chk(what, *texts):
    global bad
    for t in texts:
        ok = t in tex
        bad += not ok
        print("ok " if ok else "MISSING", what, "|", t)


def f2(x):
    return f"{x:.2f}"


def pct(x):
    return f"{100 * x:.0f}"


# Experiment 2
s = pd.read_csv(V / "exp2_stratified/summary.csv").set_index("set")
four = s.loc["four cohorts (paper)"]
chk("stratified", f"the AUC was {f2(four.stratified_auc)} (95\\% CI: {f2(four.stratified_low)}--{f2(four.stratified_high)})",
    f"{f2(four.stratified_auc)} ({f2(four.stratified_low)}--{f2(four.stratified_high)}); meta-analysis {f2(four.re_auc)} ({f2(four.re_hksj_low)}--{f2(four.re_hksj_high)}), $I^2={four.I2_pct:.0f}\\%$")
chk("meta", f"meta-analysis gave {f2(four.re_auc)} (95\\% CI: {f2(four.re_hksj_low)}--{f2(four.re_hksj_high)})",
    f"$I^2={four.I2_pct:.0f}\\%$; prediction interval for a new cohort, {f2(four.pi_low)}--{f2(four.pi_high)}")
out = s.loc["outside training study cluster (Zuo + Perez)"]
chk("outside cluster", f"the AUC was {f2(out.stratified_auc)} (95\\% CI: {f2(out.stratified_low)}--{f2(out.stratified_high)})")

# Experiment 3
e = pd.read_csv(V / "exp3_loading/retained_loading_energy.csv").set_index("dataset_id").loc["GSE167186"]
rr = [e.R_PC3, e.R_PC4, e.R_PC6]
fid = [e.r_PC3, e.r_PC4, e.r_PC6]
chk("energy", f"{pct(min(rr))}--{pct(max(rr))}\\% of the loading energy", f"correlated {f2(min(fid))} to {f2(max(fid))}")
g = pd.read_csv(V / "exp3_loading/gene_restricted_retraining.csv").set_index("dataset_id").loc["GSE167186"]
chk("restricted", f"gave an AUC of {f2(g.auc_gene_restricted)}, against {f2(g.auc_frozen)}",
    f"AUC {f2(g.auc_frozen)} ({f2(g.frozen_low)}--{f2(g.frozen_high)}) & {f2(g.auc_gene_restricted)} ({f2(g.restricted_low)}--{f2(g.restricted_high)})")

# Experiment 5
a = pd.read_csv(V / "exp5_age/age_adjusted_auc.csv").set_index("dataset_id")
chk("age zuo/perez", f"changed their AUCs by ${a.change['GSE226151']:.2f}$ and ${a.change['GSE167186']:.2f}$")
cat = a.groupby("category").change.mean()
chk("age by category", f"Mean change ${cat['sarcopenia']:.2f}$ in sarcopenia, ${cat['frailty']:.2f}$ in frailty, ${cat['disease_related_weakness']:+.2f}$ in disease",
    f"changed the AUC by ${cat['disease_related_weakness']:+.2f}$ on average", f"lowered it by {abs(cat['frailty']):.2f}")
assert len(a) == 9 and (a.groupby("category").size().reindex(["disease_related_weakness", "frailty"]) == 2).all()

# Experiment 1
c = pd.read_csv(V / "exp1_dependency/category_tests_clusters.csv")
cl = c[c.analysis == "study clusters as units"].set_index("comparison")
chk("clusters", f"grew to {f2(cl.median_difference['ageing - sarcopenia'])} for aging and {f2(cl.median_difference['disease_related_weakness - sarcopenia'])} for disease",
    f"both corrected p-values were {cl.p_holm.iloc[0]:.3f}", f"$p={cl.p_holm.iloc[0]:.3f}$ after Holm correction")
assert np.isclose(cl.p_holm.iloc[0], cl.p_holm.iloc[1])
p = pd.read_csv(V / "exp1_dependency/paired_cohorts.csv").set_index("dataset_id")
bed = p[p.category == "disuse_bed_rest"]
chk("bed rest", f"a median of only {pct(bed.paired_concordance.median())}\\% of participants per cohort (from {pct(bed.paired_concordance.min())}\\% to {pct(bed.paired_concordance.max())}\\%)",
    f"in a median of {pct(bed.paired_concordance.median())}\\% of people")
assert (bed.sign_test_p > 0.05).all()
chk("cast/training", f"in {pct(p.paired_concordance['GSE14901'])}\\% of people",
    f"{pct(p.paired_concordance['GSE157585'])}\\% and {pct(p.paired_concordance['GSE277819'])}\\% of the people")
b = pd.read_csv(V / "exp1_dependency/arena_bootstrap_original_vs_participant.csv")
bp = b[b.bootstrap.str.startswith("participant")].set_index("quantity")
bo = b[b.bootstrap.str.startswith("original")].set_index("quantity")
chk("participant T0-T6", f"(${bp.ci_low['T0 - T6']:.3f}$ to {bp.ci_high['T0 - T6']:.3f})")
chk("percentile", f"76th percentile of random models ({bo.ci_low['T0 percentile in T5 null']:.0f}--{bo.ci_high['T0 percentile in T5 null']:.0f}) & 76th ({bp.ci_low['T0 percentile in T5 null']:.0f}--{bp.ci_high['T0 percentile in T5 null']:.0f})")
loo = pd.read_csv(R / "preregistered/translator_arena/audit/leave_one_cohort_out.csv")
assert len(loo) == 31
chk("LOCO", f"between the {loo.T0_percentile.min():.0f}th and the {loo.T0_percentile.max():.0f}th percentile")

# Experiment 4
m = pd.read_csv(V / "exp4_matched/matched_report.csv").set_index("rule")
B, A = m.loc["Rule B (LASSO top 3)"], m.loc["Rule A (first 3)"]
chk("matched", f"was {int(B.T0_rank_among_trained)}th of {int(B.n_trained_references)} trained references",
    f"human-only model scored {B.T6_3comp_overall:.3f} (difference {B.T0_minus_T6_3comp:.3f}; 95\\% CI: ${bp.ci_low['T0 - T6_3B']:.3f}$ to {bp.ci_high['T0 - T6_3B']:.3f})",
    f"higher median ({B.median_T4:.3f}) than the other spaceflight muscles ({B.median_T2:.3f})",
    f"tibialis anterior dataset ({B.best_overall:.3f})", f"the original model was {int(A.T0_rank_among_trained)}th.")
assert B.T1_3comp_components == "PC4+PC6+PC3"

# Other numbers added in the revision text
sm = pd.read_csv(R / "preregistered/translator_arena/summary.csv")
chk("40 of 47", f"{int((sm.median_ageing > sm.median_sarcopenia).sum())} of the {len(sm)} references")
n = pd.read_csv(R / "extension/b2_new_cohorts_nested_cv.csv").set_index("dataset_id").auc_nested
chk("nested zuo/perez", f"the AUC was {f2(n['GSE226151'])}, against {f2(n['GSE167186'])}")
dup = pd.read_csv(R / "preregistered/translator_arena/audit/duplicate_check_by_platform.csv")
assert (dup.n_flagged == 0).all() and dup.max_between_cohort_r.max() < 0.90
chk("duplicates", f"(maximum {dup.max_between_cohort_r.max():.2f})", f"RNA sequencing, {len(dup.cohorts[0].split(', '))} cohorts; one microarray platform, {["zero","one","two","three","four","five","six","seven","eight","nine"][len(dup.cohorts[1].split(", "))]} cohorts")

# Reporting checks added after the plan (DEVIATIONS.md items 6-7)
X = V / "extra_reporting"
c3 = pd.read_csv(X / "singapore_score_correlations.csv", index_col=0)
u = pd.read_csv(X / "singapore_univariate.csv", index_col=0)
chk("collinearity", f"correlated with PC6 ($r={c3.loc['PC3', 'PC6']:.2f}$) and with PC4 ($r={c3.loc['PC3', 'PC4']:.2f}$)",
    f"lower in sarcopenia ($p={u.welch_p['PC3']:.2f}$)", f"differed on its own ($p={u.welch_p['PC4']:.3f}$)")
ag = pd.read_csv(X / "aggregation_sensitivity.csv").set_index("aggregation")
rk = ag.T0_rank_of_47
assert rk["mean of 31 AUCs"] == rk["sample-size weighted mean"] and (ag.T0_minus_T6.iloc[1:] < 0).sum() == 2
chk("aggregation", f"it was {rk['mean of 31 AUCs']}th with the mean of the 31 AUCs", f"{rk['median of 31 AUCs']}th with their median",
    f"{rk['mean of category means']}th with the mean of the category means")
pe = pd.read_csv(X / "people_count.csv").iloc[0]
chk("people", f"{pe.samples_31_cohorts:,} muscle samples from about {pe.people:,} people")
va = pd.read_csv(R / "category_discovery/A_variance.csv", index_col=0).loc["all 47"]
chk("variance split", f"cohort explained {va.cohort_pct:.0f}\\%, the reference {va.reference_pct:.0f}\\%, and {va.residual_pct:.0f}\\% remained")
pc2 = pd.read_csv(R / "preregistered/pc2_GSE144304/primary.csv").iloc[0]
assert not pc2.success_preregistered
chk("PC2 test", f"(one-sided $p={pc2.p_one_sided_negative:.2f}$)")
vd = pd.read_csv(R / "preregistered/pathway_translation/verdicts.csv").set_index("analysis")
ha = vd.loc["H-A consistency vs components"]
assert not ha.prediction_met and not vd.loc["H-B adjusted pooled effect"].prediction_met
assert not vd.loc["H-C independent frailty cohort"].prediction_met
chk("pathway test", f"(pooled effect ${ha.pooled_g:.2f}$ standard deviations, $p={ha.p_value:.2f}$, $I^2={100 * ha.i_squared:.0f}\\%$)")

# Numbers added on 01/12
smi = sm.set_index("translator")
t0, t6 = smi.loc["T0 paper: OSD-103 PC3+PC4+PC6"], smi.loc["T6 human-only: GSE111016 PCs"]
earth = smi[smi.group == "T4"].median_sarcopenia.median()
chk("sarcopenia only", f"its median AUC was {t0.median_sarcopenia:.2f}, against {earth:.2f} for the mouse muscle references from Earth and {t6.median_sarcopenia:.2f} for the human-only model")
chk("human-only pattern", f"shows the same pattern ({t6.median_ageing:.2f} for aging and {t6.median_sarcopenia:.2f} for sarcopenia)")
print("\nPROBLEMS:", bad)
