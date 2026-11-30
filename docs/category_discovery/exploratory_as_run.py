"""Post-hoc analyses A, B and C of PLAN.md. Run: py -3.12 exploratory.py"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1] / "EMG-Transfer-Learning-Small-Data"
sys.path[:0] = [str(REPO / "src"), str(REPO / "scripts" / "preregistered"), str(REPO / "scripts" / "exploratory")]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from sklearn.decomposition import PCA  # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402
import translator_arena as ta  # noqa: E402

ARENA = REPO / "results" / "preregistered" / "translator_arena"
SEED, N_PERM, N_BOOT = 2026, 1000, 2000
auc = pd.read_csv(ARENA / "auc_matrix.csv", index_col=0)
group = pd.read_csv(ARENA / "summary.csv").set_index("translator")["group"].reindex(auc.index)


# ---------------------------------------------------------------- A
def decompose(m):
    v = m.values
    grand = v.mean()
    total = ((v - grand) ** 2).sum()
    ref = v.shape[1] * ((v.mean(1) - grand) ** 2).sum()
    coh = v.shape[0] * ((v.mean(0) - grand) ** 2).sum()
    return {"n_ref": v.shape[0], "n_cohort": v.shape[1], "cohort_pct": 100 * coh / total,
            "reference_pct": 100 * ref / total, "residual_pct": 100 * (total - ref - coh) / total}


A = pd.DataFrame({"all 47": decompose(auc),
                  "muscle (T0,T1,T2,T4)": decompose(auc[group.isin(["T0", "T1", "T2", "T4"])])}).T
print("A\n", A.round(1).to_string(), flush=True)
A.to_csv(HERE / "A_variance.csv")

# ---------------------------------------------------------------- data
cohorts, category = ta.load_cohorts()
evaluation = list(auc.columns)
category = category.reindex(evaluation)
train_x, train_y = cohorts[ta.TRAIN_ID]
q = ta.load_published_mouse_loadings()[["PC3", "PC4", "PC6"]]
pca = PCA(n_components=7, random_state=0).fit(train_x.values)
axes = {"T0": q, "T6": pd.DataFrame(pca.components_.T, index=train_x.columns, columns=[f"H{i+1}" for i in range(7)])}
y = {d: (cohorts[d][1] == "SA").astype(int).values for d in evaluation}


def prepare(ax):
    tr = ta.project(train_x, ax)
    mu, sd = tr.mean().values, tr.std(ddof=0).values
    te = {d: (ta.project(cohorts[d][0], ax).values - mu) / sd for d in evaluation}
    return (tr.values - mu) / sd, te


def fit(xtr, lab):
    return LogisticRegression(C=1e6, max_iter=10_000).fit(xtr, lab).coef_[0]


def aucs_from(w, te):
    return pd.Series({d: roc_auc_score(y[d], te[d] @ w) for d in evaluation})


prep = {k: prepare(a) for k, a in axes.items()}
ytr = (train_y == "SA").astype(int).values
real = {k: aucs_from(fit(p[0], ytr), p[1]) for k, p in prep.items()}
for k, name in [("T0", "T0 paper: OSD-103 PC3+PC4+PC6"), ("T6", "T6 human-only: GSE111016 PCs")]:
    print("check", k, "max |diff| with saved AUCs:", float((real[k] - auc.loc[name]).abs().max()), flush=True)
    assert (real[k] - auc.loc[name]).abs().max() < 1e-6

# ---------------------------------------------------------------- B
rng = np.random.default_rng(SEED)
perms = [rng.permutation(ytr) for _ in range(N_PERM)]
rows = []
for k, (xtr, te) in prep.items():
    ro, rc = ta.overall(real[k], category)
    null = [ta.overall(aucs_from(fit(xtr, p), te), category) for p in perms]
    no, nc = np.array([n[0] for n in null]), pd.DataFrame([n[1] for n in null])
    rows.append({"model": k, "what": "overall", "real": ro, "null_mean": no.mean(), "null_95": np.percentile(no, 95),
                 "p": (1 + (no >= ro).sum()) / (1 + N_PERM)})
    for c in rc.index:
        rows.append({"model": k, "what": c, "real": rc[c], "null_mean": nc[c].mean(), "null_95": np.percentile(nc[c], 95),
                     "p": (1 + (nc[c] >= rc[c]).sum()) / (1 + N_PERM)})
B = pd.DataFrame(rows)
B["p_holm"] = np.nan
for k in prep:
    m = (B.model == k) & (B.what != "overall")
    p = B.loc[m, "p"].sort_values()
    adj = np.minimum(1, np.maximum.accumulate(p.values * np.arange(len(p), 0, -1)))
    B.loc[p.index, "p_holm"] = adj
print("B\n", B.round(3).to_string(), flush=True)
B.to_csv(HERE / "B_label_permutation.csv", index=False)

# ---------------------------------------------------------------- C
w = fit(prep["T0"][0], ytr)
score = {d: prep["T0"][1][d] @ w for d in evaluation}


def med(a, cat, drop=()):
    return np.median([a[d] for d in evaluation if category[d] == cat and d not in drop])


out = []
for cat in ["ageing", "disease_related_weakness"]:
    for drop in [(), ("GSE174106",)]:
        boots, brng = [], np.random.default_rng(SEED)
        need = [d for d in evaluation if category[d] in (cat, "sarcopenia")]
        for _ in range(N_BOOT):
            a = {}
            for d in need:
                i1, i0 = np.where(y[d] == 1)[0], np.where(y[d] == 0)[0]
                ix = np.r_[brng.choice(i1, len(i1)), brng.choice(i0, len(i0))]
                a[d] = roc_auc_score(y[d][ix], score[d][ix])
            boots.append(med(a, cat) - med(a, "sarcopenia", drop))
        x = [real["T0"][d] for d in evaluation if category[d] == cat]
        s = [real["T0"][d] for d in evaluation if category[d] == "sarcopenia" and d not in drop]
        out.append({"contrast": f"{cat} - sarcopenia", "dropped": ",".join(drop), "diff": np.median(x) - np.median(s),
                    "lo": np.percentile(boots, 2.5), "hi": np.percentile(boots, 97.5), "n1": len(x), "n2": len(s),
                    "mw_p_two_sided": stats.mannwhitneyu(x, s, method="exact").pvalue})
C = pd.DataFrame(out)
print("C\n", C.round(3).to_string(), flush=True)
C.to_csv(HERE / "C_aging_vs_sarcopenia.csv", index=False)
