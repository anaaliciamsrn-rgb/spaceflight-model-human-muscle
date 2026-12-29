"""Shared loading for the revision analyses (docs/revision_2026-11/PLAN.md).

Everything is computed exactly as in the arena (scripts/preregistered/translator_arena.py):
same cohorts, same within-cohort gene z-scoring, same frozen model (PC3+PC4+PC6 fitted on
GSE111016, scores standardized with the GSE111016 mean and SD). Loaded cohorts are cached in
results/revision/_cache (not part of the results).
"""

from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "preregistered"))
sys.path.insert(0, str(ROOT / "scripts" / "exploratory"))

import translator_arena as arena  # noqa: E402
from transcomp_r.analysis.statistics import transfer_scores  # noqa: E402
from transcomp_r.analysis.transcomp import load_published_mouse_loadings  # noqa: E402
from transcomp_r.data.human import load_cohort, primary_comparison  # noqa: E402
from transcomp_r.data.registry import get_dataset  # noqa: E402

OUT = ROOT / "results" / "revision"
CACHE = OUT / "_cache"
PCS = ["PC3", "PC4", "PC6"]
TRAIN = arena.TRAIN_ID
SEED = 2026
N_BOOT = 2000
ORIGINAL = ["GSE111016", "GSE111006", "GSE111010", "GSE226151", "GSE167186"]
GENERALIZATION = ["GSE111006", "GSE111010", "GSE226151", "GSE167186"]

# Study clusters fixed in PLAN.md (same GEO contact person or contact institute).
CLUSTERS = {
    "Nestle (MEMOSA)": ["GSE111016", "GSE111006", "GSE111010"],
    "Wageningen": ["GSE117525", "GSE144304", "GSE159217"],
    "INRA": ["GSE136344", "GSE174106"],
    "AbbVie contact": ["GSE157585", "GSE157712"],
    "Buck Institute": ["GSE14901", "GSE167186", "GSE8479"],
    "Mayo Clinic": ["GSE249921", "GSE97084", "GSE9103"],
}


def cluster_of(dataset_id: str) -> str:
    for name, members in CLUSTERS.items():
        if dataset_id in members:
            return name
    return dataset_id


def load() -> tuple[dict, pd.Series]:
    """(cohorts, category): cohorts[id] = (samples x genes z-scored expression, SA/C labels)."""
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / "cohorts.pkl"
    if path.exists():
        return pickle.loads(path.read_bytes())
    data = arena.load_cohorts()
    path.write_bytes(pickle.dumps(data))
    return data


def sample_info(cohorts: dict) -> dict[str, pd.DataFrame]:
    """Per-sample pair_id, age and sex for every cohort (NaN when not recorded). No imputation."""
    info = {}
    for dataset_id, (expression, labels) in cohorts.items():
        if dataset_id in ORIGINAL:
            record = get_dataset(dataset_id)
            case, control = primary_comparison(record)
            restrict = [case, control] if record.role == "extension" else None
            meta = load_cohort(dataset_id, restrict_to_groups=restrict).metadata
            frame = pd.DataFrame({"pair_id": np.nan, "age": pd.to_numeric(meta["age"], errors="coerce"),
                                  "sex": meta["sex"]}).reindex(labels.index)
        else:
            samples = pd.read_csv(arena.PANEL_DIR / dataset_id / "samples.csv",
                                  dtype={"sample_id": str, "pair_id": str}).set_index("sample_id")
            frame = pd.DataFrame({"pair_id": samples["pair_id"],
                                  "age": pd.to_numeric(samples["age"], errors="coerce"),
                                  "sex": samples["sex"]}).reindex(labels.index)
        frame["y"] = (labels == "SA").astype(int).values
        info[dataset_id] = frame
    return info


def paired_ids() -> list[str]:
    out = []
    for directory in sorted(p for p in arena.PANEL_DIR.iterdir() if (p / "meta.json").exists()):
        if json.loads((directory / "meta.json").read_text(encoding="utf-8")).get("paired"):
            out.append(directory.name)
    return out


def frozen_probabilities(cohorts: dict, axes: pd.DataFrame | None = None) -> dict[str, np.ndarray]:
    """Probabilities of the frozen model (default T0 = PC3+PC4+PC6) in every evaluation cohort."""
    axes = load_published_mouse_loadings()[PCS] if axes is None else axes
    train_expression, train_labels = cohorts[TRAIN]
    train_scores = arena.project(train_expression, axes)
    return {d: transfer_scores(train_scores, train_labels, arena.project(e, axes), list(axes.columns))
            for d, (e, _) in cohorts.items() if d != TRAIN}


def logit(p: np.ndarray) -> np.ndarray:
    p = np.clip(np.asarray(p, float), 1e-12, 1 - 1e-12)
    return np.log(p / (1 - p))


def auc(y: np.ndarray, s: np.ndarray) -> float:
    """Mann-Whitney AUC with ties counted as 0.5."""
    y = np.asarray(y)
    s = np.asarray(s, float)
    pos, neg = s[y == 1], s[y == 0]
    diff = pos[:, None] - neg[None, :]
    return float(((diff > 0).sum() + 0.5 * (diff == 0).sum()) / diff.size)


def stratified_boot_indices(y: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    return np.concatenate([rng.choice(np.where(y == k)[0], (y == k).sum()) for k in (0, 1)])


def ci(values, level: float = 0.95) -> tuple[float, float]:
    tail = (1 - level) / 2 * 100
    return float(np.percentile(values, tail)), float(np.percentile(values, 100 - tail))
