"""Dataset registry integrity and correctness of cohort labels.

Registry tests always run. Data tests run only when data/raw/ is populated
(scripts/download_data.py) and are skipped otherwise.
"""

import pandas as pd
import pytest

from transcomp_r.data.registry import REQUIRED_FIELDS, datasets_for_experiment, get_dataset, load_registry
from transcomp_r.utils.paths import RAW_DIR

ORIGINAL_HUMAN = ["GSE111016", "GSE111006", "GSE111010"]
NEW_HUMAN = ["GSE226151", "GSE167186"]


def _has(*paths: str) -> bool:
    return all((RAW_DIR / p).exists() for p in paths)


requires_human_data = pytest.mark.skipif(
    not all(get_dataset(d).path("counts").exists() for d in ORIGINAL_HUMAN + NEW_HUMAN),
    reason="human cohort files missing; run scripts/download_data.py",
)


def test_registry_has_required_fields_and_unique_ids() -> None:
    registry = load_registry()
    assert len(registry) == len(set(registry))
    for record in registry.values():
        for name in REQUIRED_FIELDS:
            assert getattr(record, name) not in (None, ""), f"{record.dataset_id}: empty {name}"


def test_original_and_new_datasets_are_separated() -> None:
    a_ids = {r.dataset_id for r in datasets_for_experiment("A")}
    new_ids = {r.dataset_id for r in datasets_for_experiment("B", role="extension")}
    assert a_ids == {"OSD-103", *ORIGINAL_HUMAN}
    assert new_ids == set(NEW_HUMAN)
    assert not a_ids & new_ids, "a new dataset must never enter Experiment A"
    for dataset_id in NEW_HUMAN:
        assert not get_dataset(dataset_id).original_paper_dataset
    for dataset_id in ORIGINAL_HUMAN + ["OSD-103"]:
        assert get_dataset(dataset_id).original_paper_dataset


def test_exploratory_datasets_never_in_a_or_b() -> None:
    for record in load_registry().values():
        if record.role == "exploratory":
            assert set(record.experiment) == {"exploratory"}


@requires_human_data
@pytest.mark.data
def test_original_cohort_sizes_match_paper() -> None:
    from transcomp_r.data.human import load_binary_cohort

    expected = {"GSE111016": (20, 20), "GSE111006": (4, 28), "GSE111010": (9, 14)}
    for dataset_id, (n_case, n_control) in expected.items():
        _, labels = load_binary_cohort(dataset_id)
        assert ((labels == "SA").sum(), (labels == "C").sum()) == (n_case, n_control)


@requires_human_data
@pytest.mark.data
def test_new_cohort_groups_match_geo_record() -> None:
    from transcomp_r.data.human import load_cohort

    gse226151 = load_cohort("GSE226151").groups().value_counts().to_dict()
    assert gse226151 == {"healthy aged": 20, "pre-sarcopenia": 20, "sarcopenia": 20}
    gse167186 = load_cohort("GSE167186").groups().value_counts().to_dict()
    assert gse167186 == {"Old Healthy": 29, "Sarcopenia": 24, "Young Healthy": 19}  # UNCLASSIFIED dropped


@requires_human_data
@pytest.mark.data
def test_labels_follow_registry_and_cohorts_do_not_mix() -> None:
    from transcomp_r.data.human import load_cohort

    seen: set[str] = set()
    for dataset_id in ORIGINAL_HUMAN + NEW_HUMAN:
        cohort = load_cohort(dataset_id)
        samples = set(cohort.expression.index)
        assert samples == set(cohort.metadata.index)
        assert not samples & seen, f"{dataset_id} shares sample IDs with another cohort"
        seen |= samples
    # GSE226151: count-matrix column "S_1" must be a sarcopenia sample, "HA_1" healthy aged.
    record = get_dataset("GSE226151")
    from transcomp_r.data.geo import read_series_matrix_characteristics

    meta = read_series_matrix_characteristics(record.path("series_matrix")).set_index("gsm")
    cohort = load_cohort("GSE226151")
    for gsm, group in cohort.groups().items():
        assert meta.loc[gsm, "disease state"] == group
        prefix = meta.loc[gsm, "title"].split(", ")[1].split()[0]
        assert {"HA": "healthy aged", "PS": "pre-sarcopenia", "S": "sarcopenia"}[prefix] == group


@requires_human_data
@pytest.mark.data
def test_binary_rejects_unknown_group() -> None:
    from transcomp_r.data.human import load_cohort

    with pytest.raises(ValueError):
        load_cohort("GSE226151").binary("sarcopenia", "not a group")


@pytest.mark.data
@pytest.mark.skipif(not _has("Q_mouse.csv"), reason="Q_mouse.csv missing")
def test_published_loadings_shape() -> None:
    from transcomp_r.analysis.transcomp import load_published_mouse_loadings

    q = load_published_mouse_loadings()
    assert q.shape == (12_484, 7)
    assert list(q.columns) == [f"PC{i}" for i in range(1, 8)]
    assert isinstance(q.index, pd.Index) and q.index.is_unique
