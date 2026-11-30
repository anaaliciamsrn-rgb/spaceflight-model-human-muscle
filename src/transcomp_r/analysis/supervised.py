"""Supervised mouse axes: PLS instead of PCA.

EXPLORATORY (scripts/exploratory/ only). TransComp-R builds the mouse axes
with PCA, which is blind to the experimental label (Flight vs Ground). This
module instead fits PLS with the mouse label as the response, so the first
latent variable (LV1) is the direction of the mouse treatment effect. Only the
MOUSE label is used to build the axes; human labels are never seen, so there
is no leakage into the human evaluation.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.cross_decomposition import PLSRegression


def fit_supervised_mouse_axes(
    mouse_scaled: pd.DataFrame, mouse_group: pd.Series, positive_label: str, n_components: int
) -> pd.DataFrame:
    """Fit PLS on the mouse data with the experimental group as response.

    Returns a genes x components matrix in the same format as Q, so it can be
    passed to `project_onto_loadings`. `x_rotations_` is used (not
    `x_loadings_`) because it is the matrix that maps new data into the latent
    space. The data are already z-scored per gene, so PLS's internal centring
    is effectively a no-op and projections are comparable to PCA's.
    """
    y = (mouse_group.loc[mouse_scaled.index] == positive_label).astype(float).values
    n = min(n_components, mouse_scaled.shape[0] - 1)
    pls = PLSRegression(n_components=n, scale=False)
    pls.fit(mouse_scaled.values, y)
    return pd.DataFrame(pls.x_rotations_, index=mouse_scaled.columns,
                        columns=[f"LV{i + 1}" for i in range(n)])


def variance_explained_by_axes(x: pd.DataFrame, axes: pd.DataFrame) -> np.ndarray:
    """Fraction of the total variance of `x` captured by each axis.

    PLS does not order components by explained variance, so this is computed
    explicitly when comparing PLS with PCA.
    """
    projected = x.values @ axes.values
    return np.var(projected, axis=0, ddof=1) / np.var(x.values, axis=0, ddof=1).sum()
