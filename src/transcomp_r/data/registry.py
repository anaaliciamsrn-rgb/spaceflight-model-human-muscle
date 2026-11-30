"""Typed access to the dataset registry (configs/datasets.yaml).

The registry is the only place where accessions, file names and group
labels are written down. Analysis code asks the registry for a dataset by
its `dataset_id` and never hard-codes these details.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import Any

import yaml

from transcomp_r.utils.paths import DATASET_REGISTRY, RAW_DIR

REQUIRED_FIELDS = (
    "dataset_id", "accession", "source", "species", "tissue", "condition",
    "experimental_group", "control_group", "sample_count", "data_type",
    "platform", "reference", "original_paper_dataset", "notes",
)


@dataclass(frozen=True)
class DatasetRecord:
    """One entry of the registry. Field meanings are documented in the YAML."""

    dataset_id: str
    accession: str
    source: str
    species: str
    tissue: str
    condition: str
    experimental_group: str
    control_group: str
    sample_count: int | str
    data_type: str
    platform: str
    reference: str
    original_paper_dataset: bool
    notes: str
    role: str
    experiment: tuple[str, ...]
    loader: str
    files: dict[str, str] = field(default_factory=dict)
    downloads: tuple[dict[str, str], ...] = ()
    secondary_groups: tuple[str, ...] = ()
    excluded_groups: tuple[str, ...] = ()
    ncbi_counts_filename: str | None = None

    def path(self, key: str) -> Path:
        """Absolute local path of the file registered under `key`."""
        return RAW_DIR / self.files[key]


@lru_cache(maxsize=None)
def _raw_registry(path: Path = DATASET_REGISTRY) -> dict[str, Any]:
    """Load configs/datasets.yaml once and cache it."""
    with open(path, encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def _clean(text: Any) -> str:
    """Collapse YAML folded-string whitespace into single spaces."""
    return " ".join(str(text).split())


def load_registry(path: Path = DATASET_REGISTRY) -> dict[str, DatasetRecord]:
    """Parse every dataset entry and validate that required fields exist."""
    records: dict[str, DatasetRecord] = {}
    for entry in _raw_registry(path)["datasets"]:
        missing = [name for name in REQUIRED_FIELDS if name not in entry]
        if missing:
            raise ValueError(f"Registry entry {entry.get('dataset_id')} lacks fields: {missing}")
        if entry["dataset_id"] in records:
            raise ValueError(f"Duplicate dataset_id in registry: {entry['dataset_id']}")
        records[entry["dataset_id"]] = DatasetRecord(
            dataset_id=entry["dataset_id"],
            accession=_clean(entry["accession"]),
            source=_clean(entry["source"]),
            species=_clean(entry["species"]),
            tissue=_clean(entry["tissue"]),
            condition=_clean(entry["condition"]),
            experimental_group=_clean(entry["experimental_group"]),
            control_group=_clean(entry["control_group"]),
            sample_count=entry["sample_count"],
            data_type=_clean(entry["data_type"]),
            platform=_clean(entry["platform"]),
            reference=_clean(entry["reference"]),
            original_paper_dataset=bool(entry["original_paper_dataset"]),
            notes=_clean(entry["notes"]),
            role=entry["role"],
            experiment=tuple(entry["experiment"]),
            loader=entry["loader"],
            files=dict(entry.get("files") or {}),
            downloads=tuple(entry.get("downloads") or ()),
            secondary_groups=tuple(entry.get("secondary_groups") or ()),
            excluded_groups=tuple(entry.get("excluded_groups") or ()),
            ncbi_counts_filename=entry.get("ncbi_counts_filename"),
        )
    return records


def get_dataset(dataset_id: str) -> DatasetRecord:
    """Return one registry record, failing loudly on unknown identifiers."""
    registry = load_registry()
    if dataset_id not in registry:
        raise KeyError(f"Unknown dataset_id {dataset_id!r}; known: {sorted(registry)}")
    return registry[dataset_id]


def datasets_for_experiment(experiment: str, role: str | None = None) -> list[DatasetRecord]:
    """Records that take part in `experiment` ("A", "B" or "exploratory")."""
    return [
        record for record in load_registry().values()
        if experiment in record.experiment and (role is None or record.role == role)
    ]


def published_artifacts() -> dict[str, dict[str, str]]:
    """Non-dataset inputs (published loadings, annotation tables)."""
    return dict(_raw_registry()["published_artifacts"])
