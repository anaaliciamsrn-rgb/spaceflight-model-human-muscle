"""Experiment B: the identical pipeline with two new cohorts (GSE226151, GSE167186),
followed by the A-vs-B comparison table and figures.

Requires the outputs of Experiment A (run scripts/run_replication.py first,
or use scripts/run_full_analysis.py). Outputs: results/extension/,
results/comparison/, results/figures/, results/tables/.

Run from the repository root:
    python scripts/run_extension.py
"""

from __future__ import annotations

from transcomp_r.experiments import comparison, extension
from transcomp_r.utils.paths import REPLICATION_DIR
from transcomp_r.visualization.figures import plot_extension


def main() -> None:
    """Run Experiment B, the A-vs-B comparison and the extension figures; exits if Experiment A outputs are missing."""
    if not (REPLICATION_DIR / "fixed_component_glm.csv").exists():
        raise SystemExit("Experiment A outputs not found. Run: python scripts/run_replication.py")
    extension.run()
    print("\nA-vs-B comparison")
    comparison.run()
    plot_extension()


if __name__ == "__main__":
    main()
