"""Create sensitivity heatmaps and parameter-response curves."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys


PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from visualization.plot_sensitivity import plot_sensitivity_results


def main(argv=None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--metrics-csv", required=True)
    parser.add_argument("--summary-csv", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument(
        "--metrics",
        default=None,
        help="Optional space/comma-separated metrics; defaults to the five core metrics.",
    )
    args = parser.parse_args(argv)
    metrics = None
    if args.metrics:
        metrics = [
            item for item in args.metrics.replace(",", " ").split() if item
        ]
    paths = plot_sensitivity_results(
        args.metrics_csv,
        args.summary_csv,
        args.output_dir,
        metrics_to_plot=metrics,
    )
    print(f"overview_heatmap: {paths['overview_heatmap']}")
    print(f"response_curves: {len(paths['response_curves'])} PDF files")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
