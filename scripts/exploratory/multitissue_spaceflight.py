"""Hypothesis 1: does the translating signal reappear in other spaceflight tissues?

EXPLORATORY analysis (not part of Experiment A or Experiment B).

Question: the signal that translates from mouse to human (mitochondrial,
PC3/PC4/PC6) -- does it reappear in OTHER mouse tissues flown in space, while
LV1 (proteolytic, dominant in the quadriceps) is specific to muscle?

For every NASA OSDR dataset with Flight vs Ground Control:
  1. same preprocessing as OSD-103 (filter >= 10 reads in >= 2 samples,
     log2(x+1), per-gene z-score WITHIN the dataset), 1:1 orthologs -> human
     symbols;
  2. contrast d = mean(Flight) - mean(Ground) over genes;
  3. |cos(d, axis)| for PC1..PC7 (published Q) and LV1, with a p-value from
     permuting the labels within the dataset (all splits, or 2000 draws);
  4. OXPHOS score: mean of d over the OXPHOS leading-edge genes (Hallmark) of
     PC3 minus the mean of d over the remaining genes, with a label-permutation
     p-value;
  5. cos(d, d_quadriceps): how much each tissue shares with the reference
     muscle.
Then a shared-direction test across tissues: mean cosine over all pairs of
contrasts vs. a null of random Gaussian vectors.

When a dataset has extra factors (e.g. Upon.euthanasia vs Carcass), only the
most frequent level is kept so that batches are not mixed.

Inputs:
    RAW_DIR / "osdr_multitissue" / "<OSD-xxx>_counts.csv", "<OSD-xxx>_samples.csv"
        (from download_osdr_multitissue.py)
    published Q_mouse and OSD-103 (via transcomp_r)
    EXPLORATORY_DIR / "gsea" / "gsea_all_results.csv" (from gsea_pc_interpretation.py)

Output:
    EXPLORATORY_DIR / "multitissue_spaceflight.csv"

How to run:
    python scripts/exploratory/multitissue_spaceflight.py
"""

from __future__ import annotations

import itertools
import sys
from collections.abc import Iterator
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd

# Sibling-script import (download_osdr_multitissue.PANEL).
sys.path.insert(0, str(Path(__file__).resolve().parent))

from download_osdr_multitissue import PANEL  # noqa: E402
from transcomp_r.analysis.supervised import fit_supervised_mouse_axes  # noqa: E402
from transcomp_r.analysis.transcomp import load_published_mouse_loadings  # noqa: E402
from transcomp_r.data.mouse import (  # noqa: E402
    build_mouse_matrix_in_human_symbols,
    preprocess_mouse_counts,
    to_human_symbols,
)
from transcomp_r.utils.paths import EXPLORATORY_DIR, RAW_DIR  # noqa: E402

DATA_DIR = RAW_DIR / "osdr_multitissue"
OUT = EXPLORATORY_DIR / "multitissue_spaceflight.csv"
GSEA_RESULTS = EXPLORATORY_DIR / "gsea" / "gsea_all_results.csv"
N_PERM = 2000


def panel() -> dict[str, tuple[str, str]]:
    """Accession -> (tissue, mission) for the OSDR download panel."""
    return {a: (t, m) for a, t, m in PANEL}


def load_dataset(acc: str) -> tuple[pd.DataFrame | None, np.ndarray | None]:
    """Preprocessed dataset in human symbols and a boolean Flight mask.

    Returns (None, None) when the design has no usable Flight/Ground contrast.
    """
    counts = pd.read_csv(DATA_DIR / f"{acc}_counts.csv", index_col=0)
    samples = pd.read_csv(DATA_DIR / f"{acc}_samples.csv", index_col=0)
    condition = samples["condition"].astype(str)
    flight = condition.str.contains("Space.Flight|Spaceflight|FLT", regex=True)
    ground = condition.str.contains("Ground.Control|Ground|GC", regex=True) & ~flight
    keep = flight | ground
    extra = condition.str.replace("Space.Flight|Ground.Control", "", regex=True).str.strip(". ")
    if extra[keep].nunique() > 1:
        top = extra[keep].value_counts().idxmax()
        keep = keep & (extra == top)
    counts = counts[[c for c in counts.columns if c in samples.index[keep]]]
    if counts.shape[1] < 4 or flight[keep].sum() < 2 or ground[keep].sum() < 2:
        return None, None
    counts = counts[counts.index.str.startswith("ENSMUSG")]
    expression = to_human_symbols(preprocess_mouse_counts(counts.T))
    return expression, flight.loc[counts.columns].values


def cos(a: np.ndarray, b: np.ndarray) -> float:
    return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))


def contrast(x: np.ndarray, mask: np.ndarray) -> np.ndarray:
    return x[mask].mean(0) - x[~mask].mean(0)


def null_masks(mask: np.ndarray, seed: int = 0) -> Iterator[np.ndarray]:
    """All label permutations if there are at most N_PERM, otherwise N_PERM random ones."""
    n, k = len(mask), int(mask.sum())
    if comb(n, k) <= N_PERM:
        for idx in itertools.combinations(range(n), k):
            permuted = np.zeros(n, bool)
            permuted[list(idx)] = True
            yield permuted
    else:
        rng = np.random.default_rng(seed)
        for _ in range(N_PERM):
            permuted = np.zeros(n, bool)
            permuted[rng.choice(n, k, replace=False)] = True
            yield permuted


def main() -> None:
    info = panel()
    mouse_x, mouse_g = build_mouse_matrix_in_human_symbols()
    lv1 = fit_supervised_mouse_axes(mouse_x, mouse_g, "Flight", 1)["LV1"]
    is_flight = (mouse_g.loc[mouse_x.index] == "Flight").values
    if cos(contrast(mouse_x.values, is_flight), lv1.values) < 0:
        lv1 = -lv1
    axes = load_published_mouse_loadings().join(lv1, how="inner")

    gsea = pd.read_csv(GSEA_RESULTS)
    lead = gsea[(gsea.PC == "PC3") & (gsea.Term.str.contains("Oxidative", case=False))].sort_values("NES").iloc[-1]
    oxphos = set(str(lead.Lead_genes).split(";"))
    print(f"axes {axes.shape}; OXPHOS leading-edge genes (PC3, {lead.library}): {len(oxphos)}")

    ref_contrast = None
    rows, vecs = [], {}
    for acc in sorted(info, key=lambda a: int(a.split("-")[1])):
        if not (DATA_DIR / f"{acc}_counts.csv").exists():
            continue
        try:
            expr, m = load_dataset(acc)
        except Exception as e:  # noqa: BLE001
            print(f"{acc}: error {e}")
            continue
        if expr is None:
            print(f"{acc}: no usable Flight/Ground design")
            continue
        genes = expr.columns.intersection(axes.index)
        x = expr[genes].values
        d = contrast(x, m)
        vecs[acc] = (genes, d)
        row = {"accession": acc, "tissue": info[acc][0], "mission": info[acc][1],
               "n_flight": int(m.sum()), "n_ground": int((~m).sum()), "genes": len(genes)}
        nulls = [contrast(x, mm) for mm in null_masks(m)]
        for col in axes.columns:
            a = axes.loc[genes, col].values
            c = cos(d, a)
            null = np.abs([cos(v, a) for v in nulls])
            row[f"cos_{col}"] = c
            row[f"p_{col}"] = float((null >= abs(c) - 1e-12).mean())
        ox = np.array([g in oxphos for g in genes])
        stat = d[ox].mean() - d[~ox].mean()
        null = np.abs([v[ox].mean() - v[~ox].mean() for v in nulls])
        row["oxphos_shift"] = stat
        row["p_oxphos"] = float((null >= abs(stat) - 1e-12).mean())
        row["n_perm"] = len(nulls)
        if acc == "OSD-103":
            ref_contrast = (genes, d)
        rows.append(row)
        print(f"{acc:8s} {info[acc][0]:18s} {row['n_flight']}v{row['n_ground']}  "
              f"PC3 {row['cos_PC3']:+.2f}({row['p_PC3']:.2f}) PC4 {row['cos_PC4']:+.2f}({row['p_PC4']:.2f}) "
              f"PC6 {row['cos_PC6']:+.2f}({row['p_PC6']:.2f}) LV1 {row['cos_LV1']:+.2f}({row['p_LV1']:.2f}) "
              f"OXPHOS {stat:+.3f}({row['p_oxphos']:.2f})")

    df = pd.DataFrame(rows)
    if ref_contrast is not None:
        ref_genes, ref_d = ref_contrast
        ref = pd.Series(ref_d, index=ref_genes)
        df["cos_with_quadriceps"] = [
            cos(pd.Series(d, index=g).reindex(g.intersection(ref_genes)).values,
                ref.reindex(g.intersection(ref_genes)).values)
            for g, d in (vecs[a] for a in df.accession)
        ]
    # Shared direction across tissues (excluding the reference quadriceps).
    others = [a for a in df.accession if a != "OSD-103"]
    common = None
    for a in others:
        g = vecs[a][0]
        common = g if common is None else common.intersection(g)
    if common is not None and len(others) >= 3:
        contrasts = np.array([pd.Series(vecs[a][1], index=vecs[a][0]).reindex(common).values for a in others])
        contrasts = contrasts / np.linalg.norm(contrasts, axis=1, keepdims=True)
        pair = [contrasts[i] @ contrasts[j] for i, j in itertools.combinations(range(len(others)), 2)]
        rng = np.random.default_rng(0)
        null = []
        for _ in range(2000):
            random_vecs = rng.standard_normal((len(others), 50))  # approximate effective dimension
            random_vecs = random_vecs / np.linalg.norm(random_vecs, axis=1, keepdims=True)
            null.append(np.mean([random_vecs[i] @ random_vecs[j]
                                 for i, j in itertools.combinations(range(len(others)), 2)]))
        print(f"\nmean cosine across {len(others)} tissues: {np.mean(pair):+.3f} "
              f"(Gaussian 50-D null: {np.mean(null):+.3f} +- {np.std(null):.3f}); {len(common)} genes")
        df.attrs["shared_direction"] = float(np.mean(pair))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT, index=False)
    print(f"\n[saved] {OUT}")


if __name__ == "__main__":
    main()
