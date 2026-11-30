"""Experiment A: replicate the published TransComp-R analysis (Ball et al. 2026).

Uses only the datasets of the original paper. Outputs: results/replication/
and the replication figure in results/figures/.

Run from the repository root:
    python scripts/run_replication.py
"""

from __future__ import annotations

from transcomp_r.experiments import replication
from transcomp_r.visualization.figures import plot_replication


def main() -> None:
    """Run Experiment A (replication of the published analysis) and plot its figure."""
    replication.run()
    plot_replication()


if __name__ == "__main__":
    main()
