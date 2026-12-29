"""Recomputes the numbers of the manuscript from saved results and checks that each one is in main.tex.

Run: python scripts/manuscript/verify_numbers.py path/to/main.tex
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
R = HERE.parents[1] / "results"
E = R / "category_discovery"
A = R / "preregistered/translator_arena"
tex = Path(sys.argv[1]).read_text(encoding="utf8")
tex = re.sub(r"(?m)^\s*%.*$", "", tex)
# expand short names and accessions
DS = {k: (n, a) for k, n, a in re.findall(r"\\defds\{(\w+)\}\{([^}]+)\}\{([^}]+)\}", tex)}
assert len(DS) == 37, len(DS)
tex = re.sub(r"\\ds\{(\w+)\}", lambda m: DS[m[1]][0], tex)
tex = re.sub(r"\\acc\{(\w+)\}", lambda m: DS[m[1]][1], tex)
bad = 0


def chk(what, *texts):
    global bad
    for t in texts:
        ok = t in tex
        bad += not ok
        print("ok " if ok else "MISSING", what, "|", t)


g = pd.read_csv(R / "replication/discovery_glm.csv").set_index("component")
chk("glm", *[f"{g.p_value[c]:.4f}" for c in ("PC3", "PC4", "PC6")], f"$p={g.p_value['PC2']:.3f}$ in this study")
ro = pd.read_csv(R / "r_original/original_glm.csv").set_index("term")["Pr(>|z|)"]
rq = pd.read_csv(R / "r_original/original_glm_with_published_q.csv").set_index("term").p_value
for c in ("PC3", "PC4", "PC6"):
    chk("table 3 " + c, f"\\textbf{{{c}}} & {g.paper_p_value[c]:.4f} & {g.p_value[c]:.4f} & {rq[c]:.4f} & {ro[c]:.4f}")
n = pd.read_csv(R / "replication/nested_cv.csv").iloc[0]
chk("nested", f"the AUC was {n.auc_naive:.2f}", f"fell to {n.auc_nested:.2f}")
l = pd.read_csv(R / "replication/discovery_lasso_frequency.csv")
assert list(l[l.selected].component) == ["PC2", "PC3", "PC4", "PC6"]
b1 = pd.read_csv(R / "extension/b1_new_cohorts_transfer_auc.csv").set_index("test")
b3 = pd.read_csv(R / "extension/b3_extended_validation_transfer_auc.csv").iloc[0]
tr = pd.read_csv(R / "replication/transfer_auc.csv").set_index("test")
chk("transfer", f"AUC {b1.auc['GSE226151']:.2f} ({b1.auc_ci_low['GSE226151']:.2f}--{b1.auc_ci_high['GSE226151']:.2f})",
    f"AUC {b1.auc['GSE167186']:.2f} ({b1.auc_ci_low['GSE167186']:.2f}--{b1.auc_ci_high['GSE167186']:.2f})",
    f"{b3.auc:.2f} (95\\% CI: {b3.auc_ci_low:.2f}--{b3.auc_ci_high:.2f})",
    f"value, {tr.auc['GSE111006']:.2f}", f"from {tr.auc_ci_low['GSE111006']:.2f} to {tr.auc_ci_high['GSE111006']:.2f}")
allc = pd.concat([b1, tr.drop("original_validation_pooled")])
assert ((allc.auc_ci_low < .5) & (allc.auc_ci_high > .5)).all()
bg = pd.read_csv(R / "extension/b1_new_cohorts_fixed_glm.csv")
p3 = bg[(bg.dataset_id == "GSE226151") & (bg.component == "PC3")].iloc[0]
chk("PC3 reversed", f"$p={p3.p_value:.3f}$; $p={p3.p_value_fdr_bh:.2f}$")
sg = pd.read_csv(R / "extension/b3_sign_concordance.csv")
assert sg.groupby("dataset_id").concordant.sum().to_dict() == {"GSE111006": 3, "GSE111010": 3, "GSE226151": 0, "GSE167186": 3}
assert (sg[sg.dataset_id != "GSE226151"].cohort_p_value > .05).all()
d = pd.read_csv(R / "transfer_panel/table2_transfer.csv")
d = d[d.stratum == "all"]
m = d.groupby("category").transfer_auc.median()
chk("panel", f"{d.n_case.sum() + d.n_control.sum():,} muscle samples", f"{m.disease_related_weakness:.2f} for disease-related weakness and {m.ageing:.2f} for aging, but {m.sarcopenia:.2f} for sarcopenia")
br = d[d.category == "disuse_bed_rest"].transfer_auc
chk("bed rest", f"median AUC of {br.median():.2f}, and its cohorts were spread between {br.min():.2f} and {br.max():.2f}")
assert d.paired_design.sum() == 10
t1 = pd.read_csv(R / "transfer_panel/table1_datasets.csv")
assert t1[(t1.dataset_id != "GSE111016")].assay.str.contains("micro").sum() == 12
im = d[d.dataset_id == "GSE14901"].iloc[0]
chk("GSE14901", f"$p={im.PC4_glm_p:.3f}$", f"AUC of {im.transfer_auc:.2f}")
assert im.PC3_glm_p > .05 and im.PC6_glm_p > .05
c = pd.read_csv(E / "C_aging_vs_sarcopenia.csv")
c["dropped"] = c.dropped.fillna("")
f = c[c.dropped == ""]
for _, q in f.iterrows():
    chk(q.contrast, f"95\\% CI: {q.lo:.2f}--{q.hi:.2f}; $p={q.mw_p_two_sided:.3f}$", f"{q['diff']:.2f} for")
holm = sorted(f.mw_p_two_sided)
chk("holm", f"both p-values were {max(2 * holm[0], holm[1]):.3f}")
print("   holm exact", 2 * holm[0], max(2 * holm[0], holm[1]))
h = c[c.dropped != ""]
chk("without GSE174106", f"0.22 for both ($p={h.mw_p_two_sided.iloc[0]:.3f}$ and $p={h.mw_p_two_sided.iloc[1]:.3f}$)")
assert (h["diff"].round(2) == .22).all()
b = pd.read_csv(E / "B_label_permutation.csv")
o = b[(b.model == "T0") & (b.what == "overall")].iloc[0]
nu = pd.read_csv(E / "B_null_overall_T0.csv").overall
two = (1 + (abs(nu - .5) >= o.real - .5).sum()) / 1001
chk("shuffle", f"{o.real:.3f}", f"mean of {nu.mean():.3f}; one-sided $p={o.p:.3f}$; two-sided $p={two:.3f}$", f"{100 * (nu <= .4).mean():.0f}\\% scored 0.40")
print("   quarter >=.60:", (nu >= .6).mean(), " min Holm:", b[b.model == "T0"].p_holm.min())
assert b[(b.model == "T0")].p_holm.min() > .05
s = pd.read_csv(A / "summary.csv")
bt = pd.read_csv(A / "audit/bootstrap_uncertainty.csv").set_index("quantity")
q = bt.loc["T0 overall"]
chk("arena", f"{q.estimate:.3f} (95\\% CI: {q.ci_low:.3f}--{q.ci_high:.3f}) and was {(s.overall > q.estimate).sum() + 1}th of {len(s)}")
q = bt.loc["T0 - T6"]
chk("T0-T6", f"$-{abs(q.estimate):.3f}$ (95\\% CI: $-{abs(q.ci_low):.3f}$ to {q.ci_high:.3f})")
pc = pd.read_csv(A / "primary_comparisons.csv", index_col=0).value
chk("null", f"random models ({pc.null_mean:.3f})", f"{pc.T0_percentile:.0f}th percentile (one-sided $p={pc.empirical_p_one_sided:.2f}$)")
e = sorted(s[s.group == "T4"].overall)
chk("earth", "{:.3f}, {:.3f}, and {:.3f}".format(*e), f"{s[s.group == 'T2'].overall.median():.2f} for other spaceflight muscles and {s[s.group == 'T3'].overall.median():.2f}")
top = s.sort_values("overall").iloc[-1]
assert "OSD-665" in top.translator and "EDL" in top.translator
chk("top", f"Flight-EDL, from the extensor digitorum longus (EDL), a leg muscle ({top.overall:.3f})")
assert (s.group.value_counts()[["T2", "T3", "T4"]].tolist() == [10, 29, 3])
t6 = s[s.group == "T6"].iloc[0]
chk("T6", f"{t6.median_ageing:.2f} for aging, {t6.median_disease_related_weakness:.2f} for disease-related weakness, and {t6.median_exercise_training:.2f} for resistance training", f"human-only model scored {t6.overall:.3f}")
pp = pd.read_csv(A / "p1_per_category_null.csv").set_index("category").T0_percentile
assert set(pp[pp >= 95].index) == {"ageing", "disease_related_weakness", "exercise_training"}
co = pd.read_csv(E / "frozen_coefficients.csv").set_index("term")
chk("equation 2", f"{co.coef_standardized.intercept:.3f} + {co.coef_standardized.PC3:.3f}\\,z_3 + {co.coef_standardized.PC4:.3f}\\,z_4 - {-co.coef_standardized.PC6:.3f}\\,z_6",
    f"({co.train_sd.PC3:.1f}, {co.train_sd.PC4:.1f}, and {co.train_sd.PC6:.1f})")
cs = pd.concat([pd.read_csv(R / "replication/cohort_summary.csv"), pd.read_csv(R / "extension/cohort_summary.csv")]).set_index("dataset_id")
for k in cs.index:
    r = cs.loc[k]
    assert re.search(rf"{k} +&.*& {r.n_case}\s*& {r.n_control}\s*& {r.genes_shared_with_q_mouse:,}", tex), k
chk("genes", f"{100 * cs.genes_shared_with_q_mouse['GSE167186'] / 12484:.0f}\\% of the model genes")
for k in ("GSE174106", "GSE14901"):
    r = t1.set_index("dataset_id").loc[k]
    assert re.search(rf"{k} +&.*& {r.n_case} & {r.n_control} & {r.genes_shared:,}", tex), k
a2 = pd.read_csv(R / "transfer_panel/table2_transfer.csv")
z = a2[a2.dataset_id == "GSE226151"].set_index("stratum")
for w, t in (("men only", "in the men"), ("women only", "in the women")):
    q = z.loc[w]
    assert (q.n_case, q.n_control) == (10, 10)
    chk("by sex", f"{q.transfer_auc:.2f} {t} (95\\% CI: {q.auc_ci_low:.2f}--{q.auc_ci_high:.2f})")
for k, q in d.set_index("dataset_id").iterrows():
    assert re.search(rf"\({k}; {q.n_case}/{q.n_control}[,)]", tex), k

# ---- checks added on 4 Dec 2026 (scripts/revision/exp6-exp8)
RV = R / "revision"
c6 = pd.read_csv(RV / "exp6_control_standardization/summary.csv").set_index("variant").loc["A: controls, all cohorts"]
chk("exp6 control-only", f"0.56 (95\% CI: {c6.pooled_lo:.2f}--{c6.pooled_hi:.2f}",
    f"AUC {c6.pooled_auc:.2f} ({c6.pooled_lo:.2f}--{c6.pooled_hi:.2f}); differences {c6.diff_aging:.2f} and {c6.diff_disease:.2f} ($p={c6.p_aging_holm:.3f}$ and {c6.p_disease_holm:.3f} after Holm")
c7 = pd.read_csv(RV / "exp7_net_weight_gsea/weight_vs_category_difference.csv").set_index("category").spearman_rho
chk("exp7 rho", f"$\\rho={c7.disease_related_weakness:.2f}$) and aging ({c7.ageing:.2f}) than with those of sarcopenia ({c7.sarcopenia:.2f}) or bed rest (${c7.disuse_bed_rest:.2f}$)")
g7 = pd.read_csv(RV / "exp7_net_weight_gsea/gsea_net_weights.csv")
ox = g7[(g7.library == "Hallmark") & (g7.Term == "Oxidative Phosphorylation")].iloc[0]
chk("exp7 oxphos", f"(normalized enrichment score ${ox.NES:.2f}$; false discovery rate {ox['FDR q-val']:.3f})")
c8 = pd.read_csv(RV / "exp8_precision/precision.csv").set_index("test")
chk("exp8 precision", f"80\% power to detect an AUC of {c8.min_detectable_auc_80pct['Four sarcopenia cohorts together']:.2f}",
    f"the detectable AUC was {c8.min_detectable_auc_80pct['Two new cohorts together (Zuo, Perez)']:.2f}",
    f"from {c8.min_detectable_auc_80pct['Perez']:.2f} in Perez to {c8.min_detectable_auc_80pct['Hertfordshire']:.2f} in Hertfordshire")

print("\nPROBLEMS:", bad)
