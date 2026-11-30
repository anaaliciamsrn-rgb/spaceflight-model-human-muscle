"""Canonical filesystem locations, resolved relative to the repository root.

Every module and script imports paths from here so that no file contains a
hard-coded absolute path and the repository can be cloned anywhere.
"""

from __future__ import annotations

from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[3]

CONFIG_DIR = PROJECT_ROOT / "configs"
DATA_DIR = PROJECT_ROOT / "data"
RAW_DIR = DATA_DIR / "raw"
PROCESSED_DIR = DATA_DIR / "processed"
RESULTS_DIR = PROJECT_ROOT / "results"

REPLICATION_DIR = RESULTS_DIR / "replication"
EXTENSION_DIR = RESULTS_DIR / "extension"
HETEROGENEITY_DIR = RESULTS_DIR / "heterogeneity"
PREREGISTERED_DIR = RESULTS_DIR / "preregistered"
R_ORIGINAL_DIR = RESULTS_DIR / "r_original"
COMPARISON_DIR = RESULTS_DIR / "comparison"
FIGURES_DIR = RESULTS_DIR / "figures"
TABLES_DIR = RESULTS_DIR / "tables"
EXPLORATORY_DIR = RESULTS_DIR / "exploratory"

DATASET_REGISTRY = CONFIG_DIR / "datasets.yaml"
ANALYSIS_CONFIG = CONFIG_DIR / "analysis.yaml"


def ensure_dir(path: Path) -> Path:
    """Create `path` (and parents) if needed and return it."""
    path.mkdir(parents=True, exist_ok=True)
    return path
