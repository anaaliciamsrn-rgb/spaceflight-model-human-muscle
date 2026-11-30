"""Run Experiment A, Experiment B, the comparison table and all figures.

Run from the repository root (after scripts/download_data.py):
    python scripts/run_full_analysis.py
"""

from __future__ import annotations

from transcomp_r.experiments import comparison, extension, replication
from transcomp_r.visualization.figures import plot_extension, plot_replication


def main() -> None:
    """Run Experiment A, then B, then the A-vs-B comparison, producing the replication and extension figures."""
    print("=" * 72 + "\nEXPERIMENT A -- REPLICATION\n" + "=" * 72)
    replication.run()
    plot_replication()
    print("\n" + "=" * 72 + "\nEXPERIMENT B -- EXTENSION\n" + "=" * 72)
    extension.run()
    print("\n" + "=" * 72 + "\nCOMPARISON A vs B\n" + "=" * 72)
    comparison.run()
    plot_extension()


if __name__ == "__main__":
    main()
