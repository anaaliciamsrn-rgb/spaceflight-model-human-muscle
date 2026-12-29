"""Draws the five figures of the manuscript from the saved results in results/. No value is typed by hand.

Run: python scripts/manuscript/make_figures.py   (writes results/figures/manuscript/*.pdf and *.png)
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch

HERE = Path(__file__).resolve().parent
RES = HERE.parents[1] / "results"
EXP = RES / "category_discovery"
ARENA = RES / "preregistered" / "translator_arena"
OUT = RES / "figures" / "manuscript"
OUT.mkdir(parents=True, exist_ok=True)
BLUE, ORANGE, GREY, INK, LIGHT = "#0072B2", "#D55E00", "#6B7280", "#1F2937", "#CBD2DB"
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["EB Garamond", "Garamond", "DejaVu Serif"], "font.size": 8,
    "axes.labelsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.edgecolor": "#9CA3AF", "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK, "ytick.color": INK,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8, "pdf.fonttype": 42,
    "mathtext.fontset": "custom", "mathtext.it": "serif:italic", "mathtext.rm": "serif"})
# Short names used in the figures (same as the top of main.tex)
NAME = {"OSD-103": "Flight-Quad", "OSD-665": "Flight-EDL", "GSE111006": "Hertfordshire", "GSE111010": "Jamaica",
        "GSE226151": "Zuo", "GSE167186": "Perez"}
LABEL = {"ageing": "Aging", "disease_related_weakness": "Disease-related weakness", "exercise_training": "Resistance training",
         "frailty": "Frailty", "disuse_unloading": "Unloading", "disuse_immobilization": "Immobilization",
         "sarcopenia": "Sarcopenia", "disuse_bed_rest": "Bed rest"}


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=300)
    plt.close(fig)
    print(name)


def letter(ax, s, x=-0.02):
    ax.text(x, 1.03, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")


# ------------------------------------------------------------------ Figure 1
def fig1():
    rows = [
        ("1. Replication", "Can the published\nresult be repeated?", BLUE,
         ["Mouse reference " + NAME["OSD-103"] + "\n6 flight, 6 ground mice\n7 components, 12,484 genes", "Singapore cohort\n20 sarcopenia, 20 controls\nscores on the components",
          "Compare p-values with\nthe published values and\nthe authors' R code"]),
        ("2. Generalization", "Does it find sarcopenia\nin other people?", BLUE,
         ["Train in Singapore:\nlogistic regression on\nPC3, PC4, and PC6", "Freeze the model:\nno refitting and no new\ncomponents",
          "AUC in 4 sarcopenia\ncohorts that were not\nused for training"]),
        ("3. Discovery", "What does it detect?", ORANGE,
         ["The same frozen model", "31 human cohorts in\n8 categories, such as\naging and bed rest", "Compare AUC between\ncategories; shuffle the\ntraining labels"]),
        ("4. Spaceflight", "Does the signal come\nfrom spaceflight?", ORANGE,
         ["Change only the mouse\nreference", "Same training cohort\nand same 31 cohorts", "Compare 47 references\nand 500 random models"])]
    fig = plt.figure(figsize=(7, 3.75))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, 7), ylim=(0, 3.75))
    ax.axis("off")
    h, w = 0.74, 1.58
    for k, (name, q, col, boxes) in enumerate(rows):
        y = 3.32 - k * 0.92
        ax.text(0.05, y + 0.17, name, fontsize=10, fontweight="bold", color=col, va="center")
        ax.text(0.05, y - 0.13, q, fontsize=8, va="center", linespacing=1.1)
        for j, t in enumerate(boxes):
            x = 1.62 + j * 1.82
            ax.add_patch(FancyBboxPatch((x, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.06",
                                        fc="#F0F6FB" if col == BLUE else "#FDF2EA", ec=col, lw=1))
            ax.text(x + w / 2, y, t, ha="center", va="center", fontsize=8, linespacing=1.15)
            if j < 2:
                ax.annotate("", (x + 1.82 - 0.02, y), (x + w + 0.02, y), arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.9, mutation_scale=8))
    save(fig, "fig1_workflow")


# ------------------------------------------------------------------ Figure 2
def fig2():
    s = pd.read_csv(RES / "replication/projected_scores.csv")
    s = s[s.dataset_id == "GSE111016"]
    p = pd.read_csv(RES / "replication/discovery_glm.csv").set_index("component")["p_value"]
    assert s.label.value_counts().to_dict() == {"SA": 20, "C": 20}
    # Standardized as in Equation 2 (mean 0, SD 1 in Singapore, SD with ddof=0 as StandardScaler).
    z = {c: (s[c] - s[c].mean()) / s[c].std(ddof=0) for c in ("PC3", "PC4", "PC6")}
    fig, axes = plt.subplots(1, 3, figsize=(7, 2.55))
    for ax, (x, y), ltr in zip(axes, [("PC3", "PC4"), ("PC3", "PC6"), ("PC4", "PC6")], "abc"):
        ax.axhline(0, color=LIGHT, lw=0.7, zorder=0)
        ax.axvline(0, color=LIGHT, lw=0.7, zorder=0)
        for lab, name, col, mk in [("SA", "Sarcopenia (20 participants)", ORANGE, "o"), ("C", "Control (20 participants)", BLUE, "s")]:
            d = s[s.label == lab]
            ax.scatter(z[x][d.index], z[y][d.index], s=18, color=col, marker=mk, edgecolor="white", linewidth=0.5, label=name)
        ax.set(xlabel=f"{x} score, standardized (p = {p[x]:.4f})", ylabel=f"{y} score, standardized (p = {p[y]:.4f})")
        letter(ax, ltr)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=2, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=1.5)
    save(fig, "fig2_replication")


# ------------------------------------------------------------------ Figure 3
def fig3():
    a = pd.read_csv(RES / "replication/transfer_auc.csv")
    b = pd.read_csv(RES / "extension/b1_new_cohorts_transfer_auc.csv")
    c = pd.read_csv(RES / "extension/b3_extended_validation_transfer_auc.csv")
    t = pd.concat([a, b, c]).set_index("test")
    rows = [("GSE111006", NAME["GSE111006"], BLUE, "o"), ("GSE111010", NAME["GSE111010"], BLUE, "o"),
            ("GSE226151", NAME["GSE226151"] + ", new cohort", ORANGE, "o"), ("GSE167186", NAME["GSE167186"] + ", new cohort", ORANGE, "o"),
            ("original_validation_pooled", "Two original cohorts together", INK, "D"),
            ("extended_validation_pooled", "Four cohorts together", INK, "D")]
    fig, ax = plt.subplots(figsize=(7, 2.6))
    ax.axvline(0.5, color=GREY, lw=0.9, ls="--", zorder=0)
    ax.axhline(3.5, color=LIGHT, lw=0.8)
    for i, (k, name, col, mk) in enumerate(rows):
        r = t.loc[k]
        ax.plot([r.auc_ci_low, r.auc_ci_high], [i, i], color=col, lw=2, solid_capstyle="round")
        ax.plot(r.auc, i, mk, color=col, ms=7, mec="white", mew=0.8)
        ax.text(1.02, i, f"{r.auc:.2f} [{r.auc_ci_low:.2f}, {r.auc_ci_high:.2f}]", va="center", fontsize=8)
    ax.set_yticks(range(len(rows)), [f"{n} ({int(t.loc[k].n_case)}/{int(t.loc[k].n_control)})" for k, n, _, _ in rows])
    ax.set(xlim=(0.2, 1.0), ylim=(5.6, -0.7), xlabel="AUC of the frozen model (95% CI)")
    ax.tick_params(axis="y", length=0)
    ax.text(0.493, -0.45, "random guess", ha="right", fontsize=8, color=GREY)
    ax.text(1.02, -0.62, "AUC [95% CI]", fontsize=8, fontweight="bold", va="center")
    fig.subplots_adjust(left=0.32, right=0.82, top=0.98, bottom=0.17)
    save(fig, "fig3_generalization")


# ------------------------------------------------------------------ Figure 4
def fig4():
    d = pd.read_csv(RES / "transfer_panel/table2_transfer.csv")
    d = d[d.stratum == "all"]
    assert len(d) == 31
    med = d.groupby("category").transfer_auc.median().sort_values(ascending=False)
    n = d.groupby("category").size()
    null = pd.read_csv(EXP / "B_null_overall_T0.csv").overall
    b = pd.read_csv(EXP / "B_label_permutation.csv")
    real = b[(b.model == "T0") & (b.what == "overall")].iloc[0]
    fig, (a, h) = plt.subplots(1, 2, figsize=(7, 3.1), gridspec_kw={"width_ratios": [1.45, 1]})
    rng = np.random.default_rng(1)
    a.axvline(0.5, color=GREY, lw=0.9, ls="--", zorder=0)
    for i, cat in enumerate(med.index):
        v = d[d.category == cat].transfer_auc.values
        col = ORANGE if cat == "sarcopenia" else BLUE
        a.plot([med[cat]] * 2, [i - 0.33, i + 0.33], color=INK, lw=2, zorder=2)
        jit = rng.uniform(-0.16, 0.16, len(v)) if len(v) > 1 else [0]
        a.scatter(v, i + np.array(jit), s=24, color=col, edgecolor="white", linewidth=0.6, zorder=3)
        a.text(1.015, i, f"{med[cat]:.2f}", va="center", fontsize=8, color=col, fontweight="bold")
    a.set_yticks(range(len(med)), [f"{LABEL[c]} ({n[c]})" for c in med.index])
    a.set(xlim=(0.3, 1.0), ylim=(7.6, -0.9), xlabel="AUC of the frozen model, one point per cohort")
    a.tick_params(axis="y", length=0)
    a.text(1.015, -0.75, "Median", fontsize=8, va="center")
    letter(a, "a")
    h.hist(null, bins=28, color=LIGHT, edgecolor="white", linewidth=0.5)
    top = h.get_ylim()[1] * 1.22
    h.axvline(real.real, color=ORANGE, lw=2)
    h.text(real.real - 0.012, top * 0.97, f"True labels\n{real.real:.3f}\n(p = {real.p:.3f})", color=ORANGE, va="top", ha="right")
    h.set(ylim=(0, top), xlabel="Overall score with shuffled labels", ylabel="Number of shuffles")
    letter(h, "b", -0.04)
    fig.tight_layout(w_pad=2.2)
    save(fig, "fig4_discovery")


# ------------------------------------------------------------------ Figure 5
def fig5():
    null = pd.read_csv(ARENA / "t5_null_overall.csv")["overall"]
    s = pd.read_csv(ARENA / "summary.csv")
    boot = pd.read_csv(ARENA / "audit/bootstrap_uncertainty.csv").set_index("quantity").estimate
    t0, t6, pct = boot["T0 overall"], boot["T6 overall"], boot["T0 percentile in T5 null"]
    rank = int((s.overall > t0).sum()) + 1
    fams = [("T1", NAME["OSD-103"] + ", all seven components", BLUE), ("T2", "Other spaceflight muscle", BLUE), ("T3", "Spaceflight, not muscle", BLUE),
            ("T4", "Mouse muscle from Earth", ORANGE), ("T6", "Human only (Singapore)", ORANGE), ("T7", "Human aging axis (GTEx)", ORANGE),
            ("T8", "Oxidative phosphorylation", ORANGE)]
    fig, (a, b) = plt.subplots(2, 1, figsize=(7, 4.5), sharex=True, gridspec_kw={"height_ratios": [1, 1.5], "hspace": 0.22})
    a.hist(null, bins=30, color=LIGHT, edgecolor="white", linewidth=0.5)
    top = a.get_ylim()[1] * 1.3
    a.axvline(t0, color=INK, lw=1.8)
    a.axvline(np.percentile(null, 95), color=GREY, lw=1.1, ls=":")
    a.text(t0 - 0.006, top * 0.97, f"Original model {t0:.3f}\n({pct:.0f}th percentile)", ha="right", va="top")
    a.text(np.percentile(null, 95) + 0.004, top * 0.97, "95th\npercentile", ha="left", va="top", color=GREY)
    a.text(0.345, top * 0.97, f"{len(null)} random models", va="top", color=GREY)
    a.set(ylim=(0, top), ylabel="Number of models")
    a.tick_params(axis="x", labelbottom=True)  # panel a shows its own x-axis labels (shared with b)
    letter(a, "a")
    rng = np.random.default_rng(3)
    for i, (code, name, col) in enumerate(fams):
        d = s[s.group == code]
        jit = rng.uniform(-0.2, 0.2, len(d)) if len(d) > 1 else np.zeros(1)
        b.scatter(d.overall, i + jit, s=22, color=col, edgecolor="white", linewidth=0.6, zorder=3)
        if len(d) > 2:
            b.plot([d.overall.median()] * 2, [i - 0.36, i + 0.36], color=INK, lw=1.4, zorder=2, alpha=0.75)
        if code == "T2":
            for (_, r), j in zip(d.iterrows(), jit):
                if r.overall == d.overall.max():
                    b.annotate(NAME["OSD-665"], (r.overall, i + j), (6, 0), textcoords="offset points", va="center", fontsize=8)
                    assert "OSD-665" in r.translator
    n = s.groupby("group").size()
    b.axvline(t0, color=INK, lw=1.8, zorder=1)
    b.set_yticks(range(len(fams)), [f"{nm} ({n[c]})" for c, nm, _ in fams])
    b.set(ylim=(6.6, -0.6), xlim=(0.34, 0.785), xlabel="Overall score (mean of the eight category medians of AUC)")
    b.tick_params(axis="y", length=0)
    b.text(t0 + 0.006, 5.0, f"Original model:", va="center"); b.text(t0 + 0.006, 5.4, f"{rank}th of {len(s)}", va="center")
    letter(b, "b")
    fig.subplots_adjust(left=0.29, right=0.985, top=0.95, bottom=0.1)
    save(fig, "fig5_spaceflight")


if __name__ == "__main__":
    import sys
    only = sys.argv[1:]
    for f in (fig1, fig2, fig3, fig4, fig5):
        if not only or f.__name__ in only:
            f()
