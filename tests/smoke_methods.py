"""Run real CLI embeddings on 160 synthetic cells, never on manuscript data."""
import argparse
import csv
from pathlib import Path
import math
import subprocess
import sys
import tempfile

import anndata
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DIMS = dict(pca=2, tsne=2, umap=2, phate=2, pacmap=2, localpacmap=2,
            scvi=20, ldvae=20, cellvgae=20, scgnn=128)
METRICS = {"pairwise_distance_spearman", "EMD", "ARI", "silhouette", "trustworthiness", "continuity"}


def rows(path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def verify(folder, method):
    key = f"X_{method}_{DIMS[method]}D"
    z = anndata.read_h5ad(folder / "Cells_160_with_embeddings.h5ad").obsm[key]
    if z.shape != (160, DIMS[method]) or not np.isfinite(z).all() or not np.any(z.std(axis=0) > 0):
        raise ValueError(f"Invalid {key} embedding in {folder}")
    scores = rows(folder / "Cells_160_metrics.csv")
    if (len(scores) != 6 or {r["metric"] for r in scores} != METRICS
            or any(r["method"] != key or not math.isfinite(float(r["value"])) for r in scores)):
        raise ValueError(f"Expected six finite metrics for {key}")
    params = rows(folder / "Cells_160_dimred_params.csv")
    if len(params) != 1 or int(params[0]["actual_dimension"]) != DIMS[method]:
        raise ValueError(f"Missing or incorrect parameters for {key}")
    if method == "cellvgae" and params[0]["cellvgae_graph_patch_applied"].lower() != "true":
        raise ValueError("CellVGAE graph correction missing")
    resources = rows(folder / "method_resource_usage.tsv", "\t")
    if len(resources) != 1 or resources[0]["status"] != "success":
        raise ValueError(f"Missing successful resource record for {key}")
    print(f"PASS {key} {z.shape} and six finite metrics", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--methods", nargs="+", choices=list(DIMS), required=True)
    parser.add_argument("--external-config", type=Path)
    args = parser.parse_args()
    if len(set(args.methods)) != len(args.methods):
        parser.error("List each method once.")
    parent = ROOT / "results"
    parent.mkdir(exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="install_check_", dir=parent))
    print(f"Test outputs: {work}", flush=True)
    source = work / "Cells_160.h5ad"
    subprocess.run([sys.executable, "examples/make_example_data.py", "--output", source],
                   cwd=ROOT, check=True)
    for method in args.methods:
        folder = work / method
        cmd = [sys.executable, "cli.py", "run", "--input", source, "--output", folder,
               "--methods", method, "--dims", str(DIMS[method]), "--label-key", "Group",
               "--data-type", "simulation", "--mode", "benchmark", "--compute-mode", "cpu",
               "--seed", "2025", "--evaluation-seed", "2025", "--hvg", "100",
               "--metric-sample", "100", "--metrics",
               "pairwise_distance_spearman EMD ARI silhouette trustworthiness_continuity"]
        if args.external_config:
            cmd.extend(["--external-config", args.external_config.resolve(strict=True)])
        subprocess.run(cmd, cwd=ROOT, check=True)
        verify(folder, method)


if __name__ == "__main__":
    main()
