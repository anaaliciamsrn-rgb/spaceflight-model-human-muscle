"""Experiment 1c and the Experiment 4 CI (PLAN.md): arena bootstrap, original vs participant resampling.

Replicates scripts/exploratory/arena_audit.py (same rng stream, seed 26) to check reproduction of
audit/bootstrap_uncertainty.csv, then repeats it resampling participants (pair_id) in the paired cohorts.
Adds T6 with three components (Rules B and A from exp4) for the T0 - T6(3) comparison.
"""

import copy
import pickle

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.decomposition import PCA

from common import CACHE, OUT, ROOT, TRAIN, arena, ci, load, load_published_mouse_loadings, paired_ids, sample_info, transfer_scores

out = OUT / "exp1_dependency"
cohorts, category_all = load()
evaluation = [c for c in cohorts if c != TRAIN]
category = category_all.reindex(evaluation)
info = sample_info(cohorts)
paired = set(paired_ids())
rng = np.random.default_rng(arena.SEED)
q = load_published_mouse_loadings()
random_sets = arena.random_axes(rng, q.index)
train_expression, train_labels = cohorts[TRAIN]
pca = PCA(n_components=7, random_state=0).fit(train_expression.values)
t6 = pd.DataFrame(pca.components_.T, index=train_expression.columns, columns=[f"H{i + 1}" for i in range(7)])
matched = pickle.loads((CACHE / "matched_components.pkl").read_bytes())
t6b = matched[("T6 human-only: GSE111016 PCs", "Rule B (LASSO top 3)")]
t6a = matched[("T6 human-only: GSE111016 PCs", "Rule A (first 3)")]
named = {"T0": q[["PC3", "PC4", "PC6"]], "T1": q, "T6": t6}
extra = {"T6_3B": t6[t6b], "T6_3A": t6[t6a]}
age = arena.gtex_age_vector()

path = CACHE / "arena_scores.pkl"
if path.exists():
    scores, labels = pickle.loads(path.read_bytes())
else:
    scores, labels = {}, {}
    for d in evaluation:
        expression, y = cohorts[d]
        rows = [transfer_scores(arena.project(train_expression, a), train_labels, arena.project(expression, a), list(a.columns))
                for a in list(named.values()) + random_sets + list(extra.values())]
        genes = expression.columns.intersection(age.index)
        rows.insert(3, expression[genes].values @ age.reindex(genes).values)
        scores[d] = np.vstack(rows)  # T0, T1, T6, T7, R1..R500, T6_3B, T6_3A
        labels[d] = (y == "SA").astype(int).to_numpy()
    path.write_bytes(pickle.dumps((scores, labels)))

NAMES = ["T0", "T1", "T6", "T7"]
NULL = slice(4, 4 + len(random_sets))
IX = {"T6_3B": 4 + len(random_sets), "T6_3A": 5 + len(random_sets)}
cats = category.unique()


def fast_auc(s, y):
    ranks = rankdata(s, axis=1)
    n1, n0 = y.sum(), len(y) - y.sum()
    return (ranks[:, y == 1].sum(axis=1) - n1 * (n1 + 1) / 2) / (n1 * n0)


def overall(aucs):
    frame = pd.DataFrame(aucs)
    return np.mean([frame[category[category == c].index].median(axis=1).to_numpy() for c in cats], axis=0)


def run(gen, participant: bool, n_boot=1000):
    boot = []
    for _ in range(n_boot):
        aucs = {}
        for d in evaluation:
            y = labels[d]
            if participant and d in paired:
                groups = info[d].reset_index(drop=True).groupby("pair_id").indices
                keys = list(groups)
                idx = np.concatenate([groups[keys[k]] for k in gen.choice(len(keys), len(keys))])
            else:
                idx = np.concatenate([gen.choice(np.where(y == k)[0], (y == k).sum()) for k in (0, 1)])
            aucs[d] = fast_auc(scores[d][:, idx], y[idx])
        boot.append(overall(aucs))
    return np.array(boot)


point = overall({d: fast_auc(scores[d], labels[d]) for d in evaluation})
state = copy.deepcopy(rng.bit_generator.state)
results = {}
for label, participant in (("original (samples within class)", False), ("participant-level in paired cohorts", True)):
    gen = np.random.default_rng()
    gen.bit_generator.state = copy.deepcopy(state)
    boot = run(gen, participant)
    rows = []
    for i, n in enumerate(NAMES):
        rows.append({"quantity": f"{n} overall", "estimate": point[i], **dict(zip(("ci_low", "ci_high"), ci(boot[:, i])))})
    for a, b in (("T0", "T6"), ("T1", "T6"), ("T0", "T7"), ("T0", "T1")):
        i, j = NAMES.index(a), NAMES.index(b)
        dd = boot[:, i] - boot[:, j]
        rows.append({"quantity": f"{a} - {b}", "estimate": point[i] - point[j], **dict(zip(("ci_low", "ci_high"), ci(dd))),
                     "share_boot_gt0": float((dd > 0).mean())})
    for key, ix in IX.items():
        dd = boot[:, 0] - boot[:, ix]
        rows.append({"quantity": f"T0 - {key}", "estimate": point[0] - point[ix], **dict(zip(("ci_low", "ci_high"), ci(dd))),
                     "share_boot_gt0": float((dd > 0).mean())})
    dd = boot[:, 0] - boot[:, NULL].mean(axis=1)
    rows.append({"quantity": "T0 - T5 null mean", "estimate": point[0] - point[NULL].mean(), **dict(zip(("ci_low", "ci_high"), ci(dd))),
                 "share_boot_gt0": float((dd > 0).mean())})
    pct = (boot[:, NULL] < boot[:, [0]]).mean(axis=1) * 100
    rows.append({"quantity": "T0 percentile in T5 null", "estimate": float((point[NULL] < point[0]).mean() * 100),
                 **dict(zip(("ci_low", "ci_high"), ci(pct))), "share_boot_gt0": float((pct > 95).mean())})
    results[label] = pd.DataFrame(rows).assign(bootstrap=label)

table = pd.concat(results.values())
table.to_csv(out / "arena_bootstrap_original_vs_participant.csv", index=False)
saved = pd.read_csv(ROOT / "results/preregistered/translator_arena/audit/bootstrap_uncertainty.csv").set_index("quantity")
orig = results["original (samples within class)"].set_index("quantity")
common_q = saved.index.intersection(orig.index)
check = (orig.loc[common_q, ["estimate", "ci_low", "ci_high"]] - saved.loc[common_q, ["estimate", "ci_low", "ci_high"]]).abs().max().max()
print("max diff vs saved audit:", check)
pd.set_option("display.width", 250)
print(table.round(3).to_string(index=False))
