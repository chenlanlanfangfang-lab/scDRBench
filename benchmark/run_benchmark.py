"""End-to-end scDRBench pipeline.

This module connects preprocessing, method adapters, and metrics:

    input h5ad
      -> sparse counts
      -> HVG selection from counts
      -> sparse log1p layer and all-cell HVG scale statistics
      -> optional 1000-cell metric sampling
      -> selected dimensionality-reduction methods
      -> metrics with user-provided label_key
      -> output h5ad + metrics csv
"""

from __future__ import annotations

from dataclasses import dataclass
import importlib.util
import json
import os
from pathlib import Path
import sys
from typing import Any, Mapping, Optional, Sequence

import pandas as pd
import scanpy as sc
from anndata import AnnData

from dimension_policy import (
    normalize_dimensions,
    phate_n_pca_for_mode,
    resolve_method_dimensions,
    validate_method_dimension,
)

from preprocessing.normalize import ensure_counts_layer, prepare_standard_layers
from preprocessing.hvg import select_hvg
from preprocessing.reference import compute_reference_scale_stats
from preprocessing.check_data import check_required_structure

from methods.pca import run_pca
from methods.tsne import run_tsne
from methods.phate import run_phate
from methods.umap import run_umap
from methods.pacmap import run_pacmap
from methods.localpacmap import run_localpacmap
from methods.scvi import run_scvi
from methods.ldvae import run_ldvae
from methods.cellvgae import run_cellvgae
from methods.scgnn import run_scgnn

from metrics.evaluate import evaluate_adata
from metrics._utils import REALDATA_LABEL_MAP, resolve_label_key
from benchmark.resource_monitor import (
    MethodResourceMonitor,
    append_method_resource_row,
    initialize_method_resource_log,
)
from benchmark.method_params import canonical_method_name, validate_method_params


DEFAULT_METHODS = (
    "pca",
    "tsne",
    "phate",
    "umap",
    "pacmap",
    "localpacmap",
    "scvi",
    "ldvae",
)


@dataclass
class BenchmarkOutputs:
    """Paths created by run_benchmark."""

    h5ad_path: str
    metrics_path: str
    params_path: str
    method_resources_path: str


def _load_mark_metric_sample():
    """
    Load preprocessing/1000cells_sampling.py.

    The filename starts with a digit, so it cannot be imported with a normal
    Python import statement.
    """
    code_root = Path(__file__).resolve().parents[1]
    sampling_path = code_root / "preprocessing" / "1000cells_sampling.py"
    if not sampling_path.exists():
        return None
    spec = importlib.util.spec_from_file_location("metric_sampling", sampling_path)
    if spec is None or spec.loader is None:
        return None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return getattr(module, "mark_metric_sample", None)


def _first_not_none(*values):
    """Return the first value that is not None, keeping empty strings valid."""
    for value in values:
        if value is not None:
            return value
    return None


def _load_external_config(config_path: Optional[str] = None) -> dict[str, Any]:
    """
    Load external tool settings for methods that run outside the main env.

    Search order:
      1. --external-config
      2. SCDRBENCH_EXTERNAL_CONFIG
      3. external_tools.local.json next to cli.py / project root
      4. external_tools.local.json in the current working directory
      5. legacy external_tools.json next to cli.py / project root
      6. legacy external_tools.json in the current working directory
    """
    code_root = Path(__file__).resolve().parents[1]
    candidates = []
    if config_path:
        explicit_path = Path(os.path.expandvars(config_path)).expanduser()
        if not explicit_path.exists():
            raise FileNotFoundError(f"External config does not exist: {explicit_path}")
        candidates.append(explicit_path)
    env_path = os.environ.get("SCDRBENCH_EXTERNAL_CONFIG")
    if env_path:
        configured_path = Path(os.path.expandvars(env_path)).expanduser()
        if not configured_path.exists():
            raise FileNotFoundError(
                "SCDRBENCH_EXTERNAL_CONFIG points to a missing file: "
                f"{configured_path}"
            )
        candidates.append(configured_path)
    candidates.extend(
        [
            code_root / "external_tools.local.json",
            Path.cwd() / "external_tools.local.json",
            code_root / "external_tools.json",
            Path.cwd() / "external_tools.json",
        ]
    )

    for candidate in candidates:
        if candidate.exists():
            with candidate.open("r", encoding="utf-8") as handle:
                data = json.load(handle)
            if not isinstance(data, dict):
                raise ValueError(f"External config must be a JSON object: {candidate}")
            return _expand_external_config(data)
    return {}


def _expand_external_config(value):
    """Expand ~ and environment variables in every string config value."""
    if isinstance(value, str):
        return os.path.expanduser(os.path.expandvars(value))
    if isinstance(value, list):
        return [_expand_external_config(item) for item in value]
    if isinstance(value, dict):
        return {key: _expand_external_config(item) for key, item in value.items()}
    return value


def _external_config_value(config: Mapping[str, Any], method: str, key: str):
    method_config = config.get(method, {})
    if isinstance(method_config, Mapping):
        return method_config.get(key)
    return None


def _sanitize_for_h5ad_write(adata: AnnData) -> None:
    """Remove h5ad-reserved dataframe columns before saving results."""
    for frame in (adata.obs, adata.var):
        if "_index" in frame.columns:
            del frame["_index"]
    if adata.raw is not None:
        raw_var = adata.raw.var
        if "_index" in raw_var.columns:
            del raw_var["_index"]


def run_preprocessing(
    adata: AnnData,
    n_hvg: int = 2000,
    counts_layer: str = "counts",
    log_layer: str = "log1p",
    scaled_layer: str = "scaled",
    hvg_key: str = "highly_variable",
    batch_key: Optional[str] = None,
    metric_sample_n: int = 1000,
    metric_sample_seed: int = 2025,
    metric_sample_obs_key: str = "metric_sample_1000",
    create_counts_if_missing: bool = False,
    counts_source_layer: str = "X",
) -> AnnData:
    """Prepare sparse inputs, HVGs, reference statistics, and sample mask."""
    if counts_layer not in adata.layers and not create_counts_if_missing:
        raise KeyError(
            f"adata.layers['{counts_layer}'] is missing. Raw counts are required."
        )
    ensure_counts_layer(
        adata,
        counts_layer=counts_layer,
        source_layer=counts_source_layer,
    )

    # seurat_v3 HVGs are selected directly from counts before log1p/scaling.
    select_hvg(
        adata,
        n_top_genes=n_hvg,
        counts_layer=counts_layer,
        hvg_key=hvg_key,
        batch_key=batch_key,
        subset=False,
        inplace=True,
    )

    # Keep counts/log1p sparse and do not materialize a full-gene scaled layer.
    prepare_standard_layers(
        adata,
        counts_layer=counts_layer,
        log_layer=log_layer,
        scaled_layer=scaled_layer,
        create_counts_if_missing=False,
        counts_source_layer=counts_source_layer,
        create_scaled=False,
    )
    compute_reference_scale_stats(
        adata,
        input_layer=log_layer,
        hvg_key=hvg_key,
        ddof=1,
    )

    mark_metric_sample = _load_mark_metric_sample()
    if mark_metric_sample is not None:
        mark_metric_sample(
            adata,
            n_cells=metric_sample_n,
            seed=metric_sample_seed,
            obs_key=metric_sample_obs_key,
            replace=False,
        )
    return adata


def _method_key(method: str, dim: int) -> str:
    return f"X_{method}_{int(dim)}D"


def run_methods(
    adata: AnnData,
    methods: Sequence[str] = DEFAULT_METHODS,
    dimensions: Optional[Sequence[int]] = None,
    seed: int = 2025,
    hvg_key: str = "highly_variable",
    batch_key: Optional[str] = None,
    mode: str = "benchmark",
    output_dir: Optional[str] = None,
    external_method_kwargs: Optional[Mapping[str, Mapping[str, object]]] = None,
    method_params: Optional[Mapping[str, Mapping[str, object]]] = None,
    dataset_name: Optional[str] = None,
    method_resource_path: Optional[str] = None,
    resource_sample_interval_sec: float = 0.2,
    seed_external_methods: bool = False,
) -> AnnData:
    """
    Run selected dimensionality-reduction methods.

    For CellVGAE and scGNN, pass method-specific paths through
    external_method_kwargs, for example:

        external_method_kwargs={
            "cellvgae": {"input_h5ad_path": "...", "output_dir": "..."},
            "scgnn": {"scgnn_dir": "...", "output_dir": "..."},
        }
    """
    methods = [m.lower() for m in methods]
    explicit_dimensions = normalize_dimensions(dimensions)
    method_dimensions = resolve_method_dimensions(
        methods,
        dimensions=explicit_dimensions,
        adata=adata,
        hvg_key=hvg_key,
    )
    dimension_policy = "explicit" if explicit_dimensions is not None else "method_default"
    external_method_kwargs = dict(external_method_kwargs or {})
    method_params = validate_method_params(method_params, methods=methods)
    output_dir = output_dir or os.getcwd()
    method_batch_key = batch_key if mode == "tool" else None

    for method in methods:
        configured_params = dict(method_params.get(canonical_method_name(method), {}))
        for dim in method_dimensions[method]:
            dim = int(dim)
            validate_method_dimension(method, dim)
            obsm_key = _method_key(method, dim)
            monitor = None
            if method_resource_path is not None:
                monitor = MethodResourceMonitor(sample_interval_sec=resource_sample_interval_sec)
                monitor.start()
            method_status = "success"
            method_error = None

            try:
                if method == "pca":
                    run_pca(adata, n_components=dim, obsm_key=obsm_key, seed=seed, hvg_key=hvg_key)
                elif method == "tsne":
                    run_tsne(adata, n_components=dim, obsm_key=obsm_key, seed=seed, hvg_key=hvg_key, **configured_params)
                elif method == "phate":
                    run_phate(
                        adata,
                        n_components=dim,
                        obsm_key=obsm_key,
                        seed=seed,
                        hvg_key=hvg_key,
                        n_pca=phate_n_pca_for_mode(mode),
                        **configured_params,
                    )
                elif method == "umap":
                    run_umap(adata, n_components=dim, obsm_key=obsm_key, seed=seed, hvg_key=hvg_key, **configured_params)
                elif method == "pacmap":
                    run_pacmap(adata, n_components=dim, obsm_key=obsm_key, seed=seed, hvg_key=hvg_key, **configured_params)
                elif method in {"localpacmap", "localmap"}:
                    run_localpacmap(adata, n_components=dim, obsm_key=obsm_key, seed=seed, hvg_key=hvg_key, **configured_params)
                elif method == "scvi":
                    kwargs = dict(external_method_kwargs.get("scvi", {}))
                    kwargs.update(configured_params)
                    kwargs.setdefault("output_dir", os.path.join(output_dir, "external", "scvi", f"{dim}D"))
                    run_scvi(adata, n_latent=dim, obsm_key=obsm_key, seed=seed, hvg_key=hvg_key, batch_key=method_batch_key, **kwargs)
                elif method in {"ldvae", "linearscvi"}:
                    kwargs = dict(external_method_kwargs.get("ldvae", {}))
                    kwargs.update(configured_params)
                    kwargs.setdefault("output_dir", os.path.join(output_dir, "external", "ldvae", f"{dim}D"))
                    run_ldvae(adata, n_latent=dim, obsm_key=obsm_key, seed=seed, hvg_key=hvg_key, batch_key=method_batch_key, **kwargs)
                elif method == "cellvgae":
                    kwargs = dict(external_method_kwargs.get("cellvgae", {}))
                    if seed_external_methods:
                        kwargs["seed"] = seed
                    kwargs.update(configured_params)
                    kwargs.setdefault("output_dir", os.path.join(output_dir, "external", "cellvgae", f"{dim}D"))
                    if "input_h5ad_path" not in kwargs:
                        raise ValueError("CellVGAE requires external_method_kwargs['cellvgae']['input_h5ad_path'].")
                    run_cellvgae(adata, n_components=dim, obsm_key=obsm_key, hvg_key=hvg_key, **kwargs)
                elif method == "scgnn":
                    kwargs = dict(external_method_kwargs.get("scgnn", {}))
                    if seed_external_methods:
                        kwargs["seed"] = seed
                    kwargs.update(configured_params)
                    kwargs.setdefault("output_dir", os.path.join(output_dir, "external", "scgnn", f"{dim}D"))
                    if "scgnn_dir" not in kwargs:
                        raise ValueError("scGNN requires external_method_kwargs['scgnn']['scgnn_dir'].")
                    run_scgnn(adata, n_components=dim, obsm_key=obsm_key, hvg_key=hvg_key, **kwargs)
                else:
                    raise ValueError(f"Unknown method: {method}")

                params = adata.uns.get("dimred_params", {}).get(obsm_key)
                if isinstance(params, dict):
                    params["dimension_policy"] = dimension_policy
                    params["actual_dimension"] = dim
                    params["configured_method_params"] = json.dumps(
                        configured_params,
                        ensure_ascii=False,
                        sort_keys=True,
                    )
            except BaseException as exc:
                method_status = "failed"
                method_error = exc
                raise
            finally:
                if monitor is not None:
                    resource_row = monitor.stop(method_status, method_error)
                    resource_row.update(
                        {
                            "dataset": dataset_name or "",
                            "n_cells": int(adata.n_obs),
                            "n_genes": int(adata.n_vars),
                            "n_hvg": (
                                int(adata.var[hvg_key].astype(bool).sum())
                                if hvg_key in adata.var
                                else int(adata.n_vars)
                            ),
                            "method": method,
                            "dim": dim,
                        }
                    )
                    append_method_resource_row(method_resource_path, resource_row)

    return adata


def run_benchmark(
    input_h5ad: str,
    output_dir: str,
    methods: Sequence[str] = DEFAULT_METHODS,
    dimensions: Optional[Sequence[int]] = None,
    label_key: Optional[str] = None,
    data_type: Optional[str] = None,
    mode: str = "benchmark",
    compute_mode: str = "cpu",
    dataset_name: Optional[str] = None,
    n_hvg: int = 2000,
    batch_key: Optional[str] = None,
    metrics: Sequence[str] = ("pairwise_distance_spearman", "EMD", "ARI", "silhouette"),
    seed: int = 2025,
    metric_sample_n: int = 1000,
    metric_sample_obs_key: str = "metric_sample_1000",
    create_counts_if_missing: bool = False,
    external_method_kwargs: Optional[Mapping[str, Mapping[str, object]]] = None,
    method_params: Optional[Mapping[str, Mapping[str, object]]] = None,
    external_config: Optional[str] = None,
    scvi_python: Optional[str] = None,
    ldvae_python: Optional[str] = None,
    cellvgae_python: Optional[str] = None,
    scgnn_dir: Optional[str] = None,
    scgnn_python: Optional[str] = None,
    scgnn_cuda_visible_devices: Optional[str] = None,
    save_h5ad: bool = True,
    evaluation_seed: Optional[int] = None,
    seed_external_methods: bool = False,
) -> BenchmarkOutputs:
    """
    Run the complete benchmark on one h5ad file.

    In benchmark mode, batch_key is used only for HVG selection. In tool mode,
    batch_key is also passed to scVI/LDVAE training when provided.

    label_key is the key point for real data: pass the exact obs column storing
    true labels, e.g. label_key="cell_type" or label_key="Major.cell.type".
    ARI and silhouette will use this column.
    """
    if mode not in {"benchmark", "tool"}:
        raise ValueError("mode must be either 'benchmark' or 'tool'.")
    if compute_mode not in {"cpu", "auto"}:
        raise ValueError("compute_mode must be either 'cpu' or 'auto'.")

    dimensions = normalize_dimensions(dimensions)
    if dimensions is not None:
        for method in methods:
            for dimension in dimensions:
                validate_method_dimension(method, dimension)

    os.makedirs(output_dir, exist_ok=True)
    input_h5ad = str(input_h5ad)
    dataset_name = dataset_name or Path(input_h5ad).stem
    method_resources_path = os.path.join(output_dir, "method_resource_usage.tsv")
    initialize_method_resource_log(method_resources_path)
    external_method_kwargs = {
        key: dict(value)
        for key, value in dict(external_method_kwargs or {}).items()
    }
    method_params = validate_method_params(method_params, methods=methods)
    method_names = {method.lower() for method in methods}
    external_config_data = _load_external_config(external_config)

    if "scvi" in method_names:
        resolved_scvi_python = _first_not_none(
            scvi_python,
            external_method_kwargs.get("scvi", {}).get("python_executable"),
            _external_config_value(external_config_data, "scvi", "python"),
            os.environ.get("SCDRBENCH_SCVI_PYTHON"),
        )
        if resolved_scvi_python is not None:
            external_method_kwargs.setdefault("scvi", {})
            external_method_kwargs["scvi"].setdefault("python_executable", resolved_scvi_python)
        if compute_mode == "cpu":
            external_method_kwargs.setdefault("scvi", {})
            external_method_kwargs["scvi"].setdefault("accelerator", "cpu")

    if "ldvae" in method_names or "linearscvi" in method_names:
        resolved_ldvae_python = _first_not_none(
            ldvae_python,
            external_method_kwargs.get("ldvae", {}).get("python_executable"),
            _external_config_value(external_config_data, "ldvae", "python"),
            _external_config_value(external_config_data, "scvi", "python"),
            os.environ.get("SCDRBENCH_LDVAE_PYTHON"),
            os.environ.get("SCDRBENCH_SCVI_PYTHON"),
        )
        if resolved_ldvae_python is not None:
            external_method_kwargs.setdefault("ldvae", {})
            external_method_kwargs["ldvae"].setdefault("python_executable", resolved_ldvae_python)
        if compute_mode == "cpu":
            external_method_kwargs.setdefault("ldvae", {})
            external_method_kwargs["ldvae"].setdefault("accelerator", "cpu")

    if "cellvgae" in method_names:
        external_method_kwargs.setdefault("cellvgae", {})
        resolved_cellvgae_python = _first_not_none(
            cellvgae_python,
            external_method_kwargs["cellvgae"].get("python_executable"),
            _external_config_value(external_config_data, "cellvgae", "python"),
            os.environ.get("SCDRBENCH_CELLVGAE_PYTHON"),
            sys.executable,
        )
        external_method_kwargs["cellvgae"].setdefault("input_h5ad_path", input_h5ad)
        external_method_kwargs["cellvgae"].setdefault("python_executable", resolved_cellvgae_python)
        if compute_mode == "cpu":
            external_method_kwargs["cellvgae"].setdefault("cuda_visible_devices", "")

    if "scgnn" in method_names:
        resolved_scgnn_dir = _first_not_none(
            scgnn_dir,
            _external_config_value(external_config_data, "scgnn", "dir"),
            os.environ.get("SCDRBENCH_SCGNN_DIR"),
        )
        if resolved_scgnn_dir is None:
            raise ValueError(
                "Running scGNN requires a source directory. Set scgnn.dir in external_tools.local.json, "
                "set SCDRBENCH_SCGNN_DIR, or pass --scgnn-dir /path/to/scGNN-master."
            )
        resolved_scgnn_python = _first_not_none(
            scgnn_python,
            _external_config_value(external_config_data, "scgnn", "python"),
            os.environ.get("SCDRBENCH_SCGNN_PYTHON"),
            "python",
        )
        if compute_mode == "cpu":
            resolved_scgnn_cuda = ""
        else:
            resolved_scgnn_cuda = _first_not_none(
                scgnn_cuda_visible_devices,
                _external_config_value(external_config_data, "scgnn", "cuda_visible_devices"),
                os.environ.get("SCDRBENCH_SCGNN_CUDA_VISIBLE_DEVICES"),
                None,
            )
        external_method_kwargs.setdefault("scgnn", {})
        external_method_kwargs["scgnn"].setdefault("scgnn_dir", resolved_scgnn_dir)
        external_method_kwargs["scgnn"].setdefault("python_executable", resolved_scgnn_python)
        external_method_kwargs["scgnn"].setdefault("cuda_visible_devices", resolved_scgnn_cuda)

    adata = sc.read_h5ad(input_h5ad)
    # Resolve optional labels before the strict input audit, using the input filename.
    label_key = label_key.strip() if label_key is not None else None
    if not label_key:
        input_stem = Path(input_h5ad).stem
        known_stem = input_stem[:-7] if input_stem.endswith("_seurat") else input_stem
        if known_stem in REALDATA_LABEL_MAP or (data_type == "simulation" and "Group" in adata.obs):
            label_key = resolve_label_key(
                adata, dataset_name=input_stem, data_type=data_type
            )
    has_counts = "counts" in adata.layers
    input_audit_result = check_required_structure(
        adata,
        required_layers=("counts",) if has_counts or not create_counts_if_missing else (),
        optional_layers=tuple(
            layer for layer in ("log1p", "scaled") if layer in adata.layers
        ),
        label_key=label_key,
        batch_key=batch_key,
        require_hvg=False,
        check_counts_like=True,
        counts_source_layer="X" if not has_counts and create_counts_if_missing else None,
        warn_missing_hvg=False,
        strict=True,
    )
    input_audit = {
        "passed": bool(input_audit_result.passed),
        "strict": True,
        "create_counts_if_missing": bool(create_counts_if_missing),
        "errors": list(input_audit_result.errors),
        "warnings": list(input_audit_result.warnings),
        "summary": dict(input_audit_result.summary),
    }
    input_audit_result.raise_if_failed()
    adata.uns.setdefault("scdrbench", {})
    adata.uns["scdrbench"]["input_audit"] = input_audit

    resolved_evaluation_seed = seed if evaluation_seed is None else int(evaluation_seed)
    run_preprocessing(
        adata,
        n_hvg=n_hvg,
        batch_key=batch_key,
        metric_sample_n=metric_sample_n,
        metric_sample_seed=resolved_evaluation_seed,
        metric_sample_obs_key=metric_sample_obs_key,
        create_counts_if_missing=create_counts_if_missing,
    )
    resolved_dimensions = resolve_method_dimensions(
        methods,
        dimensions=dimensions,
        adata=adata,
    )
    run_methods(
        adata,
        methods=methods,
        dimensions=dimensions,
        seed=seed,
        batch_key=batch_key,
        mode=mode,
        output_dir=output_dir,
        external_method_kwargs=external_method_kwargs,
        method_params=method_params,
        dataset_name=dataset_name,
        method_resource_path=method_resources_path,
        seed_external_methods=seed_external_methods,
    )

    obsm_keys = [
        _method_key(method.lower(), dim)
        for method in methods
        for dim in resolved_dimensions[method.lower()]
    ]
    metrics_df = evaluate_adata(
        adata,
        dataset_name=dataset_name,
        data_type=data_type,
        obsm_keys=obsm_keys,
        metrics=metrics,
        label_key=label_key,
        reference_layer="log1p",
        sample_obs_key=metric_sample_obs_key,
        n_sample=metric_sample_n,
        seed=resolved_evaluation_seed,
    )

    h5ad_path = os.path.join(output_dir, f"{dataset_name}_with_embeddings.h5ad")
    metrics_path = os.path.join(output_dir, f"{dataset_name}_metrics.csv")
    params_path = os.path.join(output_dir, f"{dataset_name}_dimred_params.csv")

    adata.uns.setdefault("scdrbench", {})
    adata.uns["scdrbench"].update(
        {
            "mode": mode,
            "compute_mode": compute_mode,
            "model_seed": int(seed),
            "evaluation_seed": resolved_evaluation_seed,
            "seed_external_methods": bool(seed_external_methods),
            "batch_key": batch_key,
            "batch_key_used_for_hvg": batch_key is not None,
            "batch_key_used_for_scvi_ldvae": mode == "tool" and batch_key is not None,
            "dimension_policy": "explicit" if dimensions is not None else "method_default",
            "resolved_dimensions": {
                method: list(method_dims)
                for method, method_dims in resolved_dimensions.items()
            },
            "method_params": {
                method: dict(params) for method, params in method_params.items()
            },
        }
    )
    audit_summary = input_audit["summary"]
    for method_params in adata.uns.get("dimred_params", {}).values():
        if isinstance(method_params, dict):
            method_params.update(
                {
                    "input_audit_passed": input_audit["passed"],
                    "evaluation_seed": resolved_evaluation_seed,
                    "input_audit_strict": input_audit["strict"],
                    "input_counts_audit_source": audit_summary.get("counts_audit_source"),
                    "input_counts_like": audit_summary.get("counts_like"),
                    "input_n_cells": audit_summary.get("n_cells"),
                    "input_n_genes": audit_summary.get("n_genes"),
                }
            )
    _sanitize_for_h5ad_write(adata)
    if save_h5ad:
        adata.write_h5ad(h5ad_path)
    metrics_df.to_csv(metrics_path, index=False, encoding="utf-8-sig")
    pd.DataFrame.from_dict(adata.uns.get("dimred_params", {}), orient="index").to_csv(
        params_path,
        index_label="obsm_key",
        encoding="utf-8-sig",
    )

    return BenchmarkOutputs(
        h5ad_path=h5ad_path,
        metrics_path=metrics_path,
        params_path=params_path,
        method_resources_path=method_resources_path,
    )
