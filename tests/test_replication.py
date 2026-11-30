"""Regression test: the discovery analysis must reproduce the published
p-values (Ball et al. 2026, Fig. 2) to the reported precision.

Takes about one minute (20 x 30 x 5 LASSO fits); requires the data.
"""

import pytest

from transcomp_r.data.registry import get_dataset
from transcomp_r.utils.paths import RAW_DIR

pytestmark = [
    pytest.mark.data,
    pytest.mark.slow,
    pytest.mark.skipif(
        not (RAW_DIR / "Q_mouse.csv").exists() or not get_dataset("GSE111016").path("counts").exists(),
        reason="Q_mouse.csv or GSE111016 counts missing; run scripts/download_data.py",
    ),
]


def test_discovery_reproduces_published_p_values() -> None:
    from transcomp_r.analysis.transcomp import load_published_mouse_loadings
    from transcomp_r.experiments.replication import discovery_analysis

    cohort, frequency, glm = discovery_analysis(load_published_mouse_loadings())
    assert cohort.genes_shared == 12_484
    assert set(frequency.index[frequency["selected"]]) == {"PC2", "PC3", "PC4", "PC6"}
    for component, published in {"PC3": 0.0286, "PC4": 0.0371, "PC6": 0.0253}.items():
        assert round(glm.loc[component, "p_value"], 4) == published
