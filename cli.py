"""Command-line interface for scDRBench."""

from __future__ import annotations

import argparse
import os
from typing import Optional


def _split(value: Optional[str]):
    if value is None:
        return None
    return [item for item in value.replace(",", " ").split() if item]


def _split_ints(value: Optional[str]):
    if value is None:
        return None
    values = [int(item) for item in value.replace(",", " ").split() if item]
    return values or None


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="scdrbench", description="Single-cell dimensionality-reduction benchmark.")
    sub = parser.add_subparsers(dest="command", required=True)

    run = sub.add_parser("run", help="Run preprocessing, methods, and metrics on one h5ad.")
    run.add_argument("--input", required=True, help="Input h5ad path.")
    run.add_argument("--output", required=True, help="Output directory.")
    run.add_argument("--methods", default="pca tsne phate umap pacmap scvi ldvae", help="Space/comma separated method names.")
    run.add_argument(
        "--dims",
        default=None,
        help=(
            "Space/comma separated output dimensions. When omitted or empty, "
            "use each method's default output dimension."
        ),
    )
    run.add_argument("--label-key", nargs="?", const=None, default=None, help="adata.obs column containing true labels for ARI/silhouette.")
    run.add_argument("--data-type", default=None, choices=[None, "realdata", "simulation"], help="Dataset type.")
    run.add_argument(
        "--mode",
        default="benchmark",
        choices=["benchmark", "tool"],
        help=(
            "benchmark: batch_key is only used for HVG and PHATE runs without "
            "pre-PCA; tool: batch_key is also passed to scVI/LDVAE and PHATE "
            "uses its official n_pca=100 preprocessing."
        ),
    )
    run.add_argument("--compute-mode", default="cpu", choices=["cpu", "auto"], help="cpu: force supported methods to CPU for fair runtime comparison; auto: let methods use available/default hardware.")
    run.add_argument("--hvg", type=int, default=2000, help="Number of HVGs.")
    run.add_argument("--batch-key", default=None, help="Optional adata.obs batch column. In benchmark mode it is only used for HVG selection; in tool mode it is also passed to scVI/LDVAE.")
    run.add_argument(
        "--metrics",
        default="pairwise_distance_spearman EMD ARI silhouette",
        help=(
            "Space/comma separated metrics. The legacy name "
            "distance_correlation is accepted as an alias for "
            "pairwise_distance_spearman."
        ),
    )
    run.add_argument("--seed", type=int, default=2025)
    run.add_argument("--evaluation-seed", type=int, default=None,
                     help="Fix metric sampling and KMeans independently of --seed.")
    run.add_argument("--seed-external-methods", action="store_true",
                     help="Seed scGNN/CellVGAE explicitly for seed-stability experiments.")
    run.add_argument("--metric-sample", type=int, default=1000)
    run.add_argument("--create-counts-if-missing", action="store_true")
    run.add_argument("--external-config", default=None, help="Optional JSON config for external methods such as scVI, LDVAE, CellVGAE, and scGNN.")
    run.add_argument(
        "--method-params-file",
        default=None,
        help=(
            "Optional JSON mapping of method names to validated scientific "
            "parameters. Intended for controlled sensitivity analyses."
        ),
    )
    run.add_argument(
        "--no-save-h5ad",
        action="store_true",
        help="Compute and save metrics/parameters without writing the large completed h5ad.",
    )
    run.add_argument("--scvi-python", default=None, help="Override external config: Python executable for the scVI environment.")
    run.add_argument("--ldvae-python", default=None, help="Override external config: Python executable for the LDVAE/LinearSCVI environment.")
    run.add_argument("--cellvgae-python", default=None, help="Override external config: Python executable for the CellVGAE environment.")
    run.add_argument("--scgnn-dir", default=None, help="Override external config: scGNN source directory containing scGNN.py.")
    run.add_argument("--scgnn-python", default=None, help="Override external config: Python executable for the scGNN environment.")
    run.add_argument("--scgnn-cuda-visible-devices", default=None, help="Override external config: CUDA_VISIBLE_DEVICES for scGNN. Empty string forces CPU; use '0' for GPU 0.")

    ev = sub.add_parser("evaluate", help="Evaluate h5ad files that already contain embeddings.")
    ev.add_argument("--adata-dir", required=True)
    ev.add_argument("--output-csv", required=True)
    ev.add_argument("--data-type", default=None, choices=[None, "realdata", "simulation"])
    ev.add_argument("--obsm-keys", default=None, help="Space/comma separated obsm keys. Defaults to all X_* keys.")
    ev.add_argument("--label-key", nargs="?", const=None, default=None)
    ev.add_argument("--metrics", default="pairwise_distance_spearman EMD ARI silhouette")
    ev.add_argument("--seed", type=int, default=2025)
    ev.add_argument("--metric-sample", type=int, default=1000)

    sm = sub.add_parser("summarize", help="Summarize and rank a metrics CSV.")
    sm.add_argument("--metrics-csv", required=True)
    sm.add_argument("--output-dir", required=True)

    plot = sub.add_parser("plot", help="Plot completed embeddings, metrics, and method ranks.")
    plot.add_argument("--h5ad", required=True, help="Completed h5ad containing embeddings in adata.obsm.")
    plot.add_argument("--metrics-csv", default=None, help="Optional metrics.csv for metric and rank plots.")
    plot.add_argument("--output", required=True, help="Directory in which plots will be saved.")
    plot.add_argument("--label-key", nargs="?", const=None, default=None, help="adata.obs column used to color cells.")
    plot.add_argument("--data-type", default=None, choices=[None, "realdata", "simulation"])
    plot.add_argument("--obsm-keys", default=None, help="Space/comma separated embeddings; defaults to all X_* keys.")
    plot.add_argument("--n-cols", type=int, default=3, help="Number of columns in the embedding grid.")
    plot.add_argument("--point-size", type=float, default=5, help="Scatter point size.")

    doctor = sub.add_parser(
        "doctor",
        help="Check the main environment, adapter APIs, and external method environments.",
    )
    doctor.add_argument(
        "--methods",
        default="scvi ldvae cellvgae scgnn",
        help="Space/comma separated external methods to check.",
    )
    doctor.add_argument(
        "--external-config",
        default=None,
        help="Optional external-tools JSON. Uses the normal config search order when omitted.",
    )
    doctor.add_argument(
        "--no-probe-external",
        action="store_true",
        help="Check external executable paths without starting their Python interpreters.",
    )
    doctor.add_argument(
        "--strict",
        action="store_true",
        help="Return a non-zero exit code for warnings as well as failures.",
    )
    doctor.add_argument(
        "--json",
        action="store_true",
        help="Print the machine-readable JSON report instead of the text report.",
    )

    return parser


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "run":
        from benchmark.run_benchmark import run_benchmark
        from benchmark.method_params import load_method_params

        methods = _split(args.methods)
        outputs = run_benchmark(
            input_h5ad=args.input,
            output_dir=args.output,
            methods=methods,
            dimensions=_split_ints(args.dims),
            label_key=args.label_key,
            data_type=args.data_type,
            mode=args.mode,
            compute_mode=args.compute_mode,
            n_hvg=args.hvg,
            batch_key=args.batch_key,
            metrics=_split(args.metrics),
            seed=args.seed,
            metric_sample_n=args.metric_sample,
            create_counts_if_missing=args.create_counts_if_missing,
            method_params=load_method_params(args.method_params_file),
            external_config=args.external_config,
            scvi_python=args.scvi_python,
            ldvae_python=args.ldvae_python,
            cellvgae_python=args.cellvgae_python,
            scgnn_dir=args.scgnn_dir,
            scgnn_python=args.scgnn_python,
            scgnn_cuda_visible_devices=args.scgnn_cuda_visible_devices,
            save_h5ad=not args.no_save_h5ad,
            evaluation_seed=args.evaluation_seed,
            seed_external_methods=args.seed_external_methods,
        )
        if args.no_save_h5ad:
            print("h5ad: not saved (--no-save-h5ad)")
        else:
            print(f"h5ad: {outputs.h5ad_path}")
        print(f"metrics: {outputs.metrics_path}")
        print(f"params: {outputs.params_path}")
        print(f"method resources: {outputs.method_resources_path}")
    elif args.command == "evaluate":
        from metrics.evaluate import evaluate_h5ad_dir

        df = evaluate_h5ad_dir(
            adata_dir=args.adata_dir,
            output_csv=args.output_csv,
            data_type=args.data_type,
            obsm_keys=_split(args.obsm_keys),
            metrics=_split(args.metrics),
            label_key=args.label_key,
            seed=args.seed,
            n_sample=args.metric_sample,
        )
        print(f"saved: {args.output_csv}")
        print(f"rows: {len(df)}")
    elif args.command == "summarize":
        from benchmark.summarize import summarize_file

        paths = summarize_file(args.metrics_csv, args.output_dir)
        for name, path in paths.items():
            print(f"{name}: {path}")
    elif args.command == "plot":
        from visualization.run_plot import plot_results

        paths = plot_results(
            h5ad_path=args.h5ad,
            metrics_csv=args.metrics_csv,
            output_dir=args.output,
            label_key=args.label_key,
            data_type=args.data_type,
            obsm_keys=_split(args.obsm_keys),
            n_cols=args.n_cols,
            point_size=args.point_size,
        )
        for name, path in paths.items():
            print(f"{name}: {path}")
    elif args.command == "doctor":
        from doctor import format_report, run_doctor

        report = run_doctor(
            methods=_split(args.methods) or [],
            external_config=args.external_config,
            probe_external=not args.no_probe_external,
        )
        print(format_report(report, as_json=args.json))
        has_failure = any(check["status"] == "FAIL" for check in report["checks"])
        has_warning = any(check["status"] == "WARN" for check in report["checks"])
        if has_failure or (args.strict and has_warning):
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
