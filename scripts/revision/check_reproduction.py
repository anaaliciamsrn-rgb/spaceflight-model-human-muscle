"""Reproduction check: the frozen-model AUC of every cohort must equal the saved arena and panel values."""
import numpy as np, pandas as pd
from common import OUT, load, frozen_probabilities, auc, ROOT
cohorts, category = load()
p = frozen_probabilities(cohorts)
arena_auc = pd.read_csv(ROOT/"results/preregistered/translator_arena/auc_matrix.csv", index_col=0).loc["T0 paper: OSD-103 PC3+PC4+PC6"]
panel = pd.read_csv(ROOT/"results/transfer_panel/table2_transfer.csv").query("stratum=='all'").set_index("dataset_id")["transfer_auc"]
rows=[]
for d,(e,l) in cohorts.items():
    if d=="GSE111016": continue
    a = auc((l=="SA").astype(int).values, p[d])
    rows.append(dict(dataset_id=d, recomputed=a, arena_saved=arena_auc[d], panel_saved=panel.get(d, np.nan)))
t=pd.DataFrame(rows); t["max_abs_diff"]=np.nanmax(np.abs(t[["arena_saved","panel_saved"]].values - t[["recomputed"]].values), axis=1)
OUT.mkdir(parents=True, exist_ok=True); t.to_csv(OUT/"reproduction_check_T0.csv", index=False)
print(t.round(4).to_string(index=False)); print("max diff", t.max_abs_diff.max())
