"""TransComp-R core: PCA of the reference species and projection of a second
species into that space.

Projection (paper Methods, eq. 1):

    P (s x p) = X (s x n) . Q (n x p)

    s  samples of the projected species (human)
    n  shared ortholog genes
    p  retained mouse components (80 % cumulative explained variance)
    X  z-scored human expression
    Q  mouse loadings ("gene scores") on the retained components
    P  human scores on the mouse components

Two PCA conventions exist and give different Q:

    authors' code     prcomp(t(X)): genes are observations, samples are
                      features; Q holds the gene scores. Reproduces the
                      published Q_mouse (mean |r| = 0.984 over PC1-PC7).
    Methods text      per-gene PCA (samples are observations); Q holds the
                      loadings. Mean |r| = 0.720, with the largest
                      disagreement on PC3-PC5.

The replication uses the published Q_mouse directly; the re-derivation check
uses the authors' convention.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

from transcomp_r.data.registry import published_artifacts
from transcomp_r.utils.paths import RAW_DIR


def load_published_mouse_loadings() -> pd.DataFrame:
    """Published Q_mouse: human ortholog symbols (upper case) x PC1..PC7."""
    path = RAW_DIR / published_artifacts()["q_mouse"]["file"]
    if not path.exists():
        raise FileNotFoundError(f"{path} not found; run scripts/download_data.py first.")
    loadings = pd.read_csv(path, index_col=0)
    loadings.index = loadings.index.astype(str).str.upper()
    return loadings


def _n_components_for(cumulative: np.ndarray, variance_target: float) -> int:
    """Smallest number of components whose cumulative explained variance reaches `variance_target`."""
    return int(min(np.searchsorted(cumulative, variance_target) + 1, len(cumulative)))


def fit_reference_pca_authors_convention(
    reference_scaled: pd.DataFrame, variance_target: float
) -> tuple[pd.DataFrame, np.ndarray, int]:
    """PCA as in the authors' released code: `prcomp(t(X), center=TRUE, scale=FALSE)`.

    Args:
        reference_scaled: samples x genes, already z-scored per gene.
        variance_target: cumulative explained-variance threshold.

    Returns:
        (Q: genes x retained PCs, explained-variance ratio of all PCs, n retained)
    """
    transposed = reference_scaled.T  # genes are the observations
    pca = PCA()
    gene_scores = pca.fit_transform(transposed.values)
    n_pcs = _n_components_for(np.cumsum(pca.explained_variance_ratio_), variance_target)
    loadings = pd.DataFrame(
        gene_scores[:, :n_pcs], index=transposed.index,
        columns=[f"PC{i + 1}" for i in range(n_pcs)],
    )
    return loadings, pca.explained_variance_ratio_, n_pcs


def fit_reference_pca_methods_convention(
    reference_scaled: pd.DataFrame, variance_target: float
) -> tuple[pd.DataFrame, np.ndarray, int]:
    """Per-gene PCA as described in the Methods text (samples are observations).

    Kept only to document the Methods-vs-code discrepancy; it does NOT
    reproduce the published loadings.
    """
    pca = PCA()
    pca.fit(reference_scaled.values)
    n_pcs = _n_components_for(np.cumsum(pca.explained_variance_ratio_), variance_target)
    loadings = pd.DataFrame(
        pca.components_[:n_pcs].T, index=reference_scaled.columns,
        columns=[f"PC{i + 1}" for i in range(n_pcs)],
    )
    return loadings, pca.explained_variance_ratio_, n_pcs


def project_onto_loadings(expression: pd.DataFrame, loadings: pd.DataFrame) -> pd.DataFrame:
    """P = X . Q restricted to genes present in both matrices.

    No PCA is fitted on the projected data: the axes come from `loadings`.
    """
    shared = expression.columns.intersection(loadings.index)
    if len(shared) == 0:
        raise ValueError("No genes shared between the expression matrix and the loadings.")
    scores = expression[shared].values @ loadings.loc[shared].values
    return pd.DataFrame(scores, columns=loadings.columns, index=expression.index)


def shared_gene_count(expression: pd.DataFrame, loadings: pd.DataFrame) -> int:
    """Number of genes used by `project_onto_loadings`."""
    return int(len(expression.columns.intersection(loadings.index)))


def loading_correlations(estimated: pd.DataFrame, reference: pd.DataFrame) -> pd.Series:
    """|Pearson r| per component between two loading matrices on shared genes.

    The absolute value is used because the sign of a principal component is
    arbitrary.
    """
    shared = estimated.index.intersection(reference.index)
    components = [pc for pc in reference.columns if pc in estimated.columns]
    return pd.Series({
        pc: abs(np.corrcoef(estimated.loc[shared, pc], reference.loc[shared, pc])[0, 1])
        for pc in components
    })
