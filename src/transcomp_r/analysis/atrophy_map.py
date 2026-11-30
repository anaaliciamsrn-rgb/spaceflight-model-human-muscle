"""Map of muscle-loss conditions in a shared representation space (EXPLORATORY).

Places datasets from different species and conditions in the SAME 7-PC
space (the published Q_mouse, in human-symbol space) and computes distance
tables between conditions. Used only by the exploratory scripts in
`scripts/exploratory/`; it is not part of Experiment A or B.

THREE REPRESENTATIONS, deliberately computed side by side:

  ABSOLUTE      -- centroid of each dataset's treated group. This is what was
                   originally requested. Easy to interpret, but the absolute
                   position is dominated by the study baseline (species,
                   muscle, laboratory, platform).

  CONTRAST      -- centroid(treated) - centroid(control), within the same
                   dataset. Cancels the study baseline to first order, but
                   does NOT cancel scale: we measured a 16.4x difference
                   between dataset norms, which makes the Euclidean distance
                   measure projection magnitude instead of biology.

  STANDARDIZED  -- (mean_treated - mean_control) / sd_control, per PC. This is
                   the multivariate analogue of an effect size (Cohen's d).
                   Each dataset is expressed in units of its OWN internal
                   biological variability, which makes magnitudes comparable
                   across studies with different scales.
                   THIS is the recommended primary representation.

Computing all three lets us SHOW empirically how much the conclusion changes
with the choice of representation, instead of merely asserting that it does.

Why standardize by the CONTROL group and not by the whole group: the control
group's standard deviation estimates the baseline biological variability of
that study/muscle/species without being contaminated by the treatment effect.
Standardizing by the pooled deviation would embed the effect itself in the
denominator, artificially shrinking large effects.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from sklearn.covariance import LedoitWolf


@dataclass
class ConditionGroup:
    """One dataset + condition already projected onto the shared space."""

    name: str
    species: str
    condition: str
    muscle: str
    scores_treated: pd.DataFrame         # samples x PCs
    scores_control: pd.DataFrame | None  # samples x PCs (None if there is no control)
    meta: dict = field(default_factory=dict)

    @property
    def n_treated(self) -> int:
        """Number of treated samples."""
        return len(self.scores_treated)

    @property
    def n_control(self) -> int:
        """Number of control samples (0 when the study has no control group)."""
        return 0 if self.scores_control is None else len(self.scores_control)

    @property
    def centroid_absolute(self) -> pd.Series:
        """Mean score of the treated samples, ignoring any control."""
        return self.scores_treated.mean()

    @property
    def contrast_vector(self) -> pd.Series | None:
        """Treated minus control, within the same study."""
        if self.scores_control is None:
            return None
        return self.scores_treated.mean() - self.scores_control.mean()

    # ------------------------------------------------ standardized representation

    _EPS = 1e-9

    @property
    def control_sd(self) -> pd.Series | None:
        """Per-PC standard deviation within the CONTROL group.

        This is the standardization denominator: it estimates the baseline
        biological variability of that study, uncontaminated by the treatment
        effect. At least 2 controls are needed for it to exist.
        """
        if self.scores_control is None or self.n_control < 2:
            return None
        sd = self.scores_control.std(ddof=1)
        return sd.replace(0, np.nan)

    @property
    def standardized_contrast(self) -> pd.Series | None:
        """(mean_treated - mean_control) / sd_control, per PC.

        Multivariate effect size. A value of +2.0 on PC3 means "the treated
        group lies 2 control standard deviations above the control along
        PC3", a statement that is comparable across studies with completely
        different projection scales.
        """
        sd = self.control_sd
        v = self.contrast_vector
        if sd is None or v is None:
            return None
        return (v / sd).replace([np.inf, -np.inf], np.nan)

    @property
    def standardized_scores(self) -> pd.DataFrame | None:
        """Treated samples expressed in control-sd units.

        Allows distances between DISTRIBUTIONS (energy distance, Mahalanobis)
        to be computed in a space already harmonized for scale.
        """
        sd = self.control_sd
        if sd is None or self.scores_control is None:
            return None
        centered = self.scores_treated - self.scores_control.mean()
        return (centered / sd).replace([np.inf, -np.inf], np.nan).dropna(axis=1)

    @property
    def standardized_control_scores(self) -> pd.DataFrame | None:
        """CONTROL samples on the same standardized scale (mean ~0, sd ~1).

        Serves as a reference: lets us ask whether the distance between two
        conditions is larger than the distance between their controls.
        """
        sd = self.control_sd
        if sd is None or self.scores_control is None:
            return None
        centered = self.scores_control - self.scores_control.mean()
        return (centered / sd).replace([np.inf, -np.inf], np.nan).dropna(axis=1)

    @property
    def dispersion(self) -> float:
        """Mean distance of each treated sample to its own centroid."""
        c = self.centroid_absolute.values
        d = np.linalg.norm(self.scores_treated.values - c, axis=1)
        return float(d.mean())

    def covariance(self, shrinkage: bool = True) -> np.ndarray:
        """Covariance of the treated group.

        With n of 4-20 samples and 7 dimensions, the empirical covariance is
        unstable and often ill-conditioned. LedoitWolf shrinks it towards a
        diagonal matrix, which guarantees an invertible estimate -- a
        prerequisite for Mahalanobis.
        """
        x = self.scores_treated.values
        if shrinkage:
            return LedoitWolf().fit(x).covariance_
        return np.cov(x, rowvar=False)

    def covariance_condition_number(self) -> float:
        """Condition number of the covariance WITHOUT shrinkage.

        Very high values (>1e6) indicate that the matrix is practically
        singular and that a Mahalanobis distance based on it is not
        trustworthy. Reporting this is mandatory, not optional.
        """
        try:
            cov = np.cov(self.scores_treated.values, rowvar=False)
            return float(np.linalg.cond(cov))
        except Exception:  # noqa: BLE001
            return float("inf")


# ---------------------------------------------------------------- metrics


def euclidean(a: np.ndarray, b: np.ndarray) -> float:
    """Straight-line distance between two vectors (sensitive to both magnitude and direction)."""
    return float(np.linalg.norm(a - b))


def cosine_distance(a: np.ndarray, b: np.ndarray) -> float:
    """1 - cosine. Measures difference in DIRECTION, ignoring magnitude.

    It is the right metric for asking "is it the same KIND of change?",
    whereas the vector norm answers "how LARGE?".
    """
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    if na == 0 or nb == 0:
        return float("nan")
    return float(1 - np.dot(a, b) / (na * nb))


def mahalanobis_between_groups(
    g1: ConditionGroup, g2: ConditionGroup, representation: str = "absolute"
) -> float:
    """Mahalanobis distance between two centroids using the POOLED covariance.

    WARNING: valid only if both groups have enough samples to estimate a
    covariance. Always use together with covariance_condition_number().
    With shrinkage the matrix always inverts -- which does NOT mean the
    resulting number is trustworthy.

    In the "standardized" representation the covariance is computed on the
    samples already standardized by the control sd, which removes the scale
    component of the conditioning problem (but not the small-n component).
    """
    if representation == "standardized":
        x1, x2 = g1.standardized_scores, g2.standardized_scores
        if x1 is None or x2 is None:
            return float("nan")
        shared = x1.columns.intersection(x2.columns)
        x1, x2 = x1[shared], x2[shared]
        c1 = LedoitWolf().fit(x1.values).covariance_
        c2 = LedoitWolf().fit(x2.values).covariance_
        v1 = (g1.standardized_contrast[shared]).values
        v2 = (g2.standardized_contrast[shared]).values
        diff = v1 - v2
    else:
        c1, c2 = g1.covariance(), g2.covariance()
        diff = (g1.centroid_absolute - g2.centroid_absolute).values

    n1, n2 = g1.n_treated, g2.n_treated
    pooled = ((n1 - 1) * c1 + (n2 - 1) * c2) / max(n1 + n2 - 2, 1)
    try:
        inv = np.linalg.pinv(pooled)
        return float(np.sqrt(max(diff @ inv @ diff, 0)))
    except np.linalg.LinAlgError:
        return float("nan")


def energy_distance(x: np.ndarray, y: np.ndarray) -> float:
    """Energy distance between two multivariate samples.

    Compares whole DISTRIBUTIONS, not just centroids, and -- unlike
    Mahalanobis -- does not require inverting a covariance matrix. That is
    why it is the recommended metric in our small-n regime.
    E = 2*E||X-Y|| - E||X-X'|| - E||Y-Y'||
    """
    def mean_pairwise(a: np.ndarray, b: np.ndarray) -> float:
        """Mean Euclidean distance over all pairs of rows, one row from `a` and one from `b`."""
        return float(np.mean(np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2)))

    return float(2 * mean_pairwise(x, y) - mean_pairwise(x, x) - mean_pairwise(y, y))


# ---------------------------------------------------------------- tables


def _vector_for(g: ConditionGroup, representation: str) -> pd.Series | None:
    """Per-group vector for the requested representation ('absolute', 'contrast' or 'standardized')."""
    if representation == "absolute":
        return g.centroid_absolute
    if representation == "contrast":
        return g.contrast_vector
    if representation == "standardized":
        return g.standardized_contrast
    raise ValueError(representation)


def _distribution_for(g: ConditionGroup, representation: str) -> pd.DataFrame | None:
    """Individual samples, for metrics that compare distributions."""
    if representation == "standardized":
        return g.standardized_scores
    return g.scores_treated


def usable_groups(groups: list[ConditionGroup], representation: str) -> list[ConditionGroup]:
    """Groups that have a vector in this representation (a group without a control has no contrast)."""
    return [g for g in groups if _vector_for(g, representation) is not None]


def centroid_table(groups: list[ConditionGroup], representation: str = "absolute") -> pd.DataFrame:
    """Table of dataset x PC1..PCk in the requested representation."""
    rows = {}
    for g in groups:
        v = _vector_for(g, representation)
        if v is not None:
            rows[g.name] = v
    return pd.DataFrame(rows).T


def distance_matrix(
    groups: list[ConditionGroup], metric: str = "euclidean", representation: str = "absolute"
) -> pd.DataFrame:
    """Square matrix of distances between conditions."""
    usable = usable_groups(groups, representation)
    names = [g.name for g in usable]
    out = pd.DataFrame(np.zeros((len(usable), len(usable))), index=names, columns=names)

    for i, g1 in enumerate(usable):
        for j, g2 in enumerate(usable):
            if i == j:
                continue
            v1 = _vector_for(g1, representation).values
            v2 = _vector_for(g2, representation).values

            if metric == "euclidean":
                d = euclidean(v1, v2)
            elif metric == "cosine":
                d = cosine_distance(v1, v2)
            elif metric == "mahalanobis":
                d = mahalanobis_between_groups(g1, g2, representation=representation)
            elif metric == "energy":
                d1 = _distribution_for(g1, representation)
                d2 = _distribution_for(g2, representation)
                shared = d1.columns.intersection(d2.columns)
                d = energy_distance(d1[shared].values, d2[shared].values)
            else:
                raise ValueError(metric)
            out.iloc[i, j] = d
    return out


def bootstrap_distance_ci(
    g1: ConditionGroup,
    g2: ConditionGroup,
    metric: str = "cosine",
    representation: str = "standardized",
    n_boot: int = 2000,
    seed: int = 0,
) -> tuple[float, float, float]:
    """95% bootstrap confidence interval for the distance between two
    conditions.

    Resamples the SAMPLES of each group (treated and control) with
    replacement and recomputes the distance. With n=2 in a group the interval
    is huge -- which is exactly the information the point estimate hides.

    Returns (point estimate, 2.5th percentile, 97.5th percentile).
    """
    rng = np.random.default_rng(seed)
    point = None
    boots = []

    for it in range(n_boot + 1):
        pair = []
        ok = True
        for g in (g1, g2):
            if it == 0:  # first iteration = point estimate, no resampling
                sub = g
            else:
                t_idx = rng.integers(0, g.n_treated, g.n_treated)
                treated = g.scores_treated.iloc[t_idx]
                control = None
                if g.scores_control is not None and g.n_control > 0:
                    c_idx = rng.integers(0, g.n_control, g.n_control)
                    control = g.scores_control.iloc[c_idx]
                sub = ConditionGroup(
                    name=g.name, species=g.species, condition=g.condition, muscle=g.muscle,
                    scores_treated=treated, scores_control=control,
                )
            v = _vector_for(sub, representation)
            if v is None or v.isna().any():
                ok = False
                break
            pair.append(v.values)
        if not ok:
            continue

        d = cosine_distance(*pair) if metric == "cosine" else euclidean(*pair)
        if it == 0:
            point = d
        elif np.isfinite(d):
            boots.append(d)

    if point is None or not boots:
        return (float("nan"), float("nan"), float("nan"))
    return (float(point), float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5)))


def per_component_distance_table(
    groups: list[ConditionGroup], representation: str = "absolute"
) -> pd.DataFrame:
    """One row per pair of conditions, one column per PC.

    Reveals cases where two conditions are close overall but diverge
    strongly along one specific axis -- information the aggregate distance
    hides.
    """
    usable = usable_groups(groups, representation)
    rows = []
    for i, g1 in enumerate(usable):
        for g2 in usable[i + 1:]:
            v1, v2 = _vector_for(g1, representation), _vector_for(g2, representation)
            diff = (v1 - v2).abs()
            row = {"dataset_A": g1.name, "dataset_B": g2.name}
            row.update({f"|d_{pc}|": diff[pc] for pc in diff.index})
            row["euclidean_total"] = float(np.linalg.norm((v1 - v2).values))
            row["cosine_distance"] = cosine_distance(v1.values, v2.values)
            # which PC dominates the difference between the two conditions
            row["dominant_PC"] = diff.idxmax()
            row["dominant_PC_fraction"] = float(diff.max() / diff.sum()) if diff.sum() > 0 else np.nan
            rows.append(row)
    return pd.DataFrame(rows)


def group_summary_table(groups: list[ConditionGroup]) -> pd.DataFrame:
    """Structure of each group: n, dispersion, covariance conditioning."""
    rows = []
    for g in groups:
        std_v = g.standardized_contrast
        rows.append({
            "dataset": g.name,
            "species": g.species,
            "condition": g.condition,
            "muscle": g.muscle,
            "n_treated": g.n_treated,
            "n_control": g.n_control,
            "dispersion": g.dispersion,
            "contrast_norm_raw": (
                float(np.linalg.norm(g.contrast_vector.values))
                if g.contrast_vector is not None else np.nan
            ),
            "contrast_norm_standardized": (
                float(np.linalg.norm(std_v.dropna().values)) if std_v is not None else np.nan
            ),
            "max_abs_effect_size": (
                float(std_v.abs().max()) if std_v is not None else np.nan
            ),
            "cov_condition_number": g.covariance_condition_number(),
            "mahalanobis_trustworthy": g.covariance_condition_number() < 1e6 and g.n_treated > 7,
        })
    return pd.DataFrame(rows)
