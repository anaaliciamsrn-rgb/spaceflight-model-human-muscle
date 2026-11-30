"""Ortholog mapping (needs the MGI tables) and the two PCA conventions."""

import numpy as np
import pandas as pd
import pytest

from transcomp_r.analysis.transcomp import (
    fit_reference_pca_authors_convention,
    fit_reference_pca_methods_convention,
    loading_correlations,
    project_onto_loadings,
)
from transcomp_r.data.orthologs import (
    ORTHOLOG_DIR,
    convert_mouse_ensembl_to_human_symbol,
    load_ensembl_to_mouse_symbol,
    load_mouse_to_human_symbol,
)

requires_mgi = pytest.mark.skipif(
    not (ORTHOLOG_DIR / "HOM_MouseHumanSequence.rpt").exists()
    or not (ORTHOLOG_DIR / "MGI_Gene_Model_Coord.rpt").exists(),
    reason="MGI tables missing; run scripts/download_data.py",
)


@requires_mgi
def test_ensembl_to_mouse_symbol_parses_ragged_file() -> None:
    """Regression: the MGI file has 15 header columns and 16 data columns."""
    mapping = load_ensembl_to_mouse_symbol()
    assert len(mapping) > 20_000
    assert mapping.index.str.startswith("ENSMUSG").all()
    assert "ENSMUSG00000027596" in mapping.index


@requires_mgi
def test_mouse_to_human_is_one_to_one_and_uppercase() -> None:
    mapping = load_mouse_to_human_symbol(strict_one_to_one=True)
    assert len(mapping) > 15_000
    assert not mapping.index.duplicated().any()
    assert (mapping == mapping.str.upper()).all()
    assert mapping.get("Aldh1l1") == "ALDH1L1"


@requires_mgi
def test_strict_filter_is_more_restrictive() -> None:
    assert len(load_mouse_to_human_symbol(True)) < len(load_mouse_to_human_symbol(False))


@requires_mgi
def test_convert_drops_unmappable_ids() -> None:
    ids = pd.Index(["ENSMUSG00000027596", "ENSMUSG_DOES_NOT_EXIST", "ENSMUSG00000030359"])
    mapped = convert_mouse_ensembl_to_human_symbol(ids)
    assert "ENSMUSG_DOES_NOT_EXIST" not in mapped.index
    assert len(mapped) <= 2


def test_authors_convention_returns_gene_indexed_loadings() -> None:
    rng = np.random.default_rng(0)
    genes = [f"GENE_{i}" for i in range(50)]
    x = pd.DataFrame(rng.normal(size=(10, 50)), columns=genes)
    loadings, variance, n_pcs = fit_reference_pca_authors_convention(x, 0.80)
    assert list(loadings.index) == genes
    assert loadings.shape[1] == n_pcs
    assert np.cumsum(variance)[n_pcs - 1] >= 0.80 - 1e-9
    assert project_onto_loadings(x, loadings).shape == (10, n_pcs)


def test_conventions_differ() -> None:
    rng = np.random.default_rng(1)
    x = pd.DataFrame(rng.normal(size=(12, 60)), columns=[f"GENE_{i}" for i in range(60)])
    authors, _, _ = fit_reference_pca_authors_convention(x, 0.80)
    methods, _, _ = fit_reference_pca_methods_convention(x, 0.80)
    assert not np.allclose(authors["PC1"].values, methods["PC1"].values)
    correlations = loading_correlations(methods, authors)
    assert ((correlations >= 0) & (correlations <= 1)).all()


def test_projection_uses_only_shared_genes() -> None:
    q = pd.DataFrame({"PC1": [1.0, 2.0, 3.0], "PC2": [0.5, -0.5, 1.0]}, index=["A", "B", "C"])
    x = pd.DataFrame({"A": [1.0, 0.0], "B": [0.0, 1.0], "X": [9.0, 9.0]}, index=["h1", "h2"])
    scores = project_onto_loadings(x, q)
    assert scores.shape == (2, 2)
    assert np.isclose(scores.loc["h1", "PC1"], 1.0)
    assert np.isclose(scores.loc["h2", "PC2"], -0.5)
