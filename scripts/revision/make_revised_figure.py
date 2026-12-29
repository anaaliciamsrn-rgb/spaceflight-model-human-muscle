"""Revised generalization figure: the original rows plus the within-cohort AUC and the random-effects meta-analysis.

The original figure (scripts/manuscript/make_figures.py, fig3) is not changed.
Writes results/revision/figures/fig3_generalization_revised.pdf and .png.
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "manuscript"))
import make_figures as mf  # noqa: E402  (only styles and constants; no figure is redrawn on import)

mf.OUT = ROOT / "results" / "revision" / "figures"
mf.OUT.mkdir(parents=True, exist_ok=True)
plt = mf.plt
R = ROOT / "results"
a = pd.read_csv(R / "replication/transfer_auc.csv")
b = pd.read_csv(R / "extension/b1_new_cohorts_transfer_auc.csv")
c = pd.read_csv(R / "extension/b3_extended_validation_transfer_auc.csv")
t = pd.concat([a, b, c]).set_index("test")
s = pd.read_csv(R / "revision/exp2_stratified/summary.csv").set_index("set").loc["four cohorts (paper)"]
t.loc["within"] = {"auc": s.stratified_auc, "auc_ci_low": s.stratified_low, "auc_ci_high": s.stratified_high,
                   "n_case": t.loc["extended_validation_pooled", "n_case"], "n_control": t.loc["extended_validation_pooled", "n_control"]}
t.loc["meta"] = {"auc": s.re_auc, "auc_ci_low": s.re_hksj_low, "auc_ci_high": s.re_hksj_high,
                 "n_case": t.loc["extended_validation_pooled", "n_case"], "n_control": t.loc["extended_validation_pooled", "n_control"]}
rows = [("GSE111006", mf.NAME["GSE111006"], mf.BLUE, "o"), ("GSE111010", mf.NAME["GSE111010"], mf.BLUE, "o"),
        ("GSE226151", mf.NAME["GSE226151"] + ", new cohort", mf.ORANGE, "o"),
        ("GSE167186", mf.NAME["GSE167186"] + ", new cohort", mf.ORANGE, "o"),
        ("original_validation_pooled", "Two original cohorts together", mf.INK, "D"),
        ("extended_validation_pooled", "Four cohorts together", mf.INK, "D"),
        ("within", "Four cohorts, pairs within each cohort", mf.INK, "D"),
        ("meta", "Four cohorts, meta-analysis", mf.INK, "D")]
fig, ax = plt.subplots(figsize=(5.6, 3.0))  # drawn at its printed size (0.8 of the text width), so labels stay 8 pt
ax.axvline(0.5, color=mf.GREY, lw=0.9, ls="--", zorder=0)
ax.axhline(3.5, color=mf.LIGHT, lw=0.8)
for i, (k, name, col, mk) in enumerate(rows):
    r = t.loc[k]
    ax.plot([r.auc_ci_low, r.auc_ci_high], [i, i], color=col, lw=2, solid_capstyle="round")
    ax.plot(r.auc, i, mk, color=col, ms=7, mec="white", mew=0.8)
    ax.text(1.02, i, f"{r.auc:.2f} [{r.auc_ci_low:.2f}, {r.auc_ci_high:.2f}]", va="center", fontsize=8)
ax.set_yticks(range(len(rows)), [f"{n} ({int(t.loc[k].n_case)}/{int(t.loc[k].n_control)})" for k, n, _, _ in rows])
ax.set(xlim=(0.2, 1.0), ylim=(len(rows) - 0.4, -0.7), xlabel="AUC of the frozen model (95% CI)")
ax.tick_params(axis="y", length=0)
ax.text(0.493, -0.45, "chance", ha="right", fontsize=8, color=mf.GREY)
ax.text(1.02, -0.62, "AUC [95% CI]", fontsize=8, fontweight="bold", va="center")
fig.subplots_adjust(left=0.43, right=0.79, top=0.97, bottom=0.15)
mf.save(fig, "fig3_generalization_revised")
