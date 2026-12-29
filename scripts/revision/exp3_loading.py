"""Experiment 3 (PLAN.md): retained loading energy, score fidelity, gene-restricted retraining."""

import numpy as np
import pandas as pd
from scipy import stats

from common import (N_BOOT, OUT, PCS, ROOT, SEED, TRAIN, arena, auc, ci, frozen_probabilities, load,
                    load_published_mouse_loadings, sample_info, stratified_boot_indices, transfer_scores)
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression

out = OUT / "exp3_loading"
out.mkdir(parents=True, exist_ok=True)
cohorts, category = load()
info = sample_info(cohorts)
q = load_published_mouse_loadings()
p = frozen_probabilities(cohorts)
table1 = pd.read_csv(ROOT / "results/transfer_panel/table1_datasets.csv").set_index("dataset_id")

train_x, train_lab = cohorts[TRAIN]
ytrain = (train_lab == "SA").astype(int)
full_scores = arena.project(train_x, q)
scaler = StandardScaler().fit(full_scores[PCS])
model = LogisticRegression(C=1e6, max_iter=10_000).fit(scaler.transform(full_scores[PCS]), ytrain)
beta = model.coef_[0]
lp_full = scaler.transform(full_scores[PCS]) @ beta

rows = []
for d, (x, _) in cohorts.items():
    genes = x.columns.intersection(q.index)
    energy = (q.loc[genes] ** 2).sum() / (q ** 2).sum()
    tg = train_x.columns.intersection(genes)
    restricted = arena.project(train_x[tg], q.loc[tg])
    fidelity = {k: np.corrcoef(full_scores[k], restricted[k])[0, 1] for k in q.columns}
    lp_restricted = ((restricted[PCS] - scaler.mean_) / scaler.scale_).to_numpy() @ beta
    row = {"dataset_id": d, "category": category.get(d, "sarcopenia"), "assay": table1.loc[d, "assay"],
           "n_genes": len(genes), "coverage_pct": 100 * len(genes) / len(q),
           **{f"R_{k}": energy[k] for k in q.columns},
           "min_R_PC3_PC4_PC6": energy[PCS].min(),
           **{f"r_{k}": fidelity[k] for k in PCS},
           "r_linear_predictor": np.corrcoef(lp_full, lp_restricted)[0, 1],
           "auc_frozen": auc(info[d]["y"].to_numpy(), p[d]) if d != TRAIN else np.nan}
    row["materially_reduced"] = bool(row["min_R_PC3_PC4_PC6"] < 0.80)
    row["material_fidelity_loss"] = bool(min(row["r_PC3"], row["r_PC4"], row["r_PC6"], row["r_linear_predictor"]) < 0.90)
    rows.append(row)
energy = pd.DataFrame(rows)
energy.to_csv(out / "retained_loading_energy.csv", index=False)

# 3c: gene-restricted retraining for cohorts with coverage < 90 %
low = energy.loc[(energy.coverage_pct < 90) & (energy.dataset_id != TRAIN), "dataset_id"].tolist()
retrain = []
for d in low:
    x, lab = cohorts[d]
    genes = x.columns.intersection(q.index)
    tg = train_x.columns.intersection(genes)
    pr = transfer_scores(arena.project(train_x[tg], q.loc[tg, PCS]), train_lab,
                         arena.project(x[genes], q.loc[genes, PCS]), PCS)
    y = info[d]["y"].to_numpy()
    rng = np.random.default_rng(SEED)
    diffs, a_boot, b_boot = [], [], []
    for _ in range(N_BOOT):
        i = stratified_boot_indices(y, rng)
        a, b = auc(y[i], p[d][i]), auc(y[i], pr[i])
        a_boot.append(a); b_boot.append(b); diffs.append(b - a)
    retrain.append({"dataset_id": d, "coverage_pct": 100 * len(genes) / len(q),
                    "auc_frozen": auc(y, p[d]), "frozen_low": ci(a_boot)[0], "frozen_high": ci(a_boot)[1],
                    "auc_gene_restricted": auc(y, pr), "restricted_low": ci(b_boot)[0], "restricted_high": ci(b_boot)[1],
                    "difference": auc(y, pr) - auc(y, p[d]), "diff_low": ci(diffs)[0], "diff_high": ci(diffs)[1],
                    "spearman_scores": stats.spearmanr(p[d], pr)[0]})
retrain = pd.DataFrame(retrain)
retrain.to_csv(out / "gene_restricted_retraining.csv", index=False)

# 3d: association across the 31 evaluation cohorts (descriptive)
ev = energy[energy.dataset_id != TRAIN].copy()
ev["auc_dev"] = (ev.auc_frozen - 0.5).abs()
assoc = []
for subset, frame in (("all 31", ev), ("RNA-seq only", ev[ev.assay == "RNA-seq"]), ("microarray only", ev[ev.assay != "RNA-seq"])):
    for target in ("auc_frozen", "auc_dev"):
        r, pv = stats.spearmanr(frame["min_R_PC3_PC4_PC6"], frame[target])
        assoc.append({"subset": subset, "n": len(frame), "outcome": target, "spearman_rho": r, "p": pv})
assoc = pd.DataFrame(assoc)
assoc.to_csv(out / "association_energy_performance.csv", index=False)

pd.set_option("display.width", 250)
cols = ["dataset_id", "assay", "coverage_pct", "R_PC3", "R_PC4", "R_PC6", "r_PC3", "r_PC4", "r_PC6", "r_linear_predictor", "auc_frozen"]
print(energy.sort_values("coverage_pct")[cols].round(3).head(12).to_string(index=False))
print("min R over all eval cohorts:", energy[["R_PC3", "R_PC4", "R_PC6"]].min().round(3).to_dict(),
      "| any materially reduced:", energy.materially_reduced.any(), "| any fidelity loss:", energy.material_fidelity_loss.any())
print(retrain.round(3).to_string(index=False))
print(assoc.round(3).to_string(index=False))
