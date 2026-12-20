"""
Data checking utilities for scDRBench preprocessing.

This module validates whether an AnnData object follows the benchmark-ready
structure used in this project:

    adata.layers["counts"]   raw count matrix
    adata.layers["log1p"]    library-size normalized and log1p-transformed data
    adata.layers["scaled"]   scaled data, usually based on log1p expression
    adata.var["highly_variable"]  HVG mask
    adata.obs[label_key]     biological labels for ARI / silhouette, if available
    adata.obs[batch_key]     batch labels, if available

The functions avoid densifying large sparse matrices unless explicitly needed.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Optional, Sequence, Dict, Any, Tuple, Union
import warnings

import numpy as np
import pandas as pd
from scipy import sparse
from anndata import AnnData


MatrixLike = Union[np.ndarray, sparse.spmatrix]


@dataclass
class CheckResult:
    """Container for data-checking results."""
    passed: bool
    errors: list[str]
    warnings: list[str]
    summary: Dict[str, Any]

    def raise_if_failed(self) -> None:
        if not self.passed:
            msg = "AnnData check failed:\n" + "\n".join(f"- {e}" for e in self.errors)
            raise ValueError(msg)


def _get_matrix(adata: AnnData, layer: Optional[str] = None) -> MatrixLike:
    """Return adata.X or a named layer."""
    if layer is None or layer == "X":
        if adata.X is None:
            raise KeyError("adata.X is None.")
        return adata.X

    if layer not in adata.layers:
        raise KeyError(f"Layer '{layer}' not found in adata.layers.")
    return adata.layers[layer]


def _matrix_min_max(X: MatrixLike, sample_n: int = 200_000) -> Tuple[float, float]:
    """
    Estimate min/max without forcing a large sparse matrix to dense.

    For sparse matrices, implicit zeros are included in min/max.
    For dense matrices, large arrays are sampled for speed.
    """
    if sparse.issparse(X):
        data = X.data
        if data.size == 0:
            return 0.0, 0.0
        if data.size > sample_n:
            rng = np.random.default_rng(2025)
            data = rng.choice(data, size=sample_n, replace=False)
        min_val = min(float(np.min(data)), 0.0)
        max_val = max(float(np.max(data)), 0.0)
        return min_val, max_val

    arr = np.asarray(X)
    if arr.size > sample_n:
        rng = np.random.default_rng(2025)
        flat = arr.ravel()
        idx = rng.choice(flat.size, size=sample_n, replace=False)
        arr = flat[idx]
    return float(np.nanmin(arr)), float(np.nanmax(arr))


def _has_nan_or_inf(X: MatrixLike, sample_n: int = 200_000) -> bool:
    """Check whether a matrix contains NaN or Inf, using sampling for large dense data."""
    if sparse.issparse(X):
        data = X.data
        if data.size == 0:
            return False
        if data.size > sample_n:
            rng = np.random.default_rng(2025)
            data = rng.choice(data, size=sample_n, replace=False)
        return bool(~np.isfinite(data).all())

    arr = np.asarray(X)
    if arr.size > sample_n:
        rng = np.random.default_rng(2025)
        flat = arr.ravel()
        idx = rng.choice(flat.size, size=sample_n, replace=False)
        arr = flat[idx]
    return bool(~np.isfinite(arr).all())


def _looks_integer_count(X: MatrixLike, sample_n: int = 200_000, atol: float = 1e-6) -> bool:
    """
    Heuristic check for count-like data.

    This does not require every entry to be inspected for large matrices.
    """
    if sparse.issparse(X):
        data = X.data
        if data.size == 0:
            return True
        if data.size > sample_n:
            rng = np.random.default_rng(2025)
            data = rng.choice(data, size=sample_n, replace=False)
        values = data
    else:
        arr = np.asarray(X)
        if arr.size > sample_n:
            rng = np.random.default_rng(2025)
            flat = arr.ravel()
            idx = rng.choice(flat.size, size=sample_n, replace=False)
            values = flat[idx]
        else:
            values = arr.ravel()

    values = values[np.isfinite(values)]
    if values.size == 0:
        return True
    return bool(np.all(values >= -atol) and np.allclose(values, np.round(values), atol=atol))


def ensure_obs_var_names_unique(
    adata: AnnData,
    make_unique: bool = False,
) -> AnnData:
    """
    Check or make obs_names and var_names unique.

    Parameters
    ----------
    adata
        AnnData object.
    make_unique
        If True, modify adata in place by making obs_names and var_names unique.
        If False, raise ValueError when duplicates are found.

    Returns
    -------
    AnnData
        The same AnnData object.
    """
    duplicated_obs = int(adata.obs_names.duplicated().sum())
    duplicated_var = int(adata.var_names.duplicated().sum())

    if duplicated_obs > 0 or duplicated_var > 0:
        if make_unique:
            adata.obs_names_make_unique()
            adata.var_names_make_unique()
        else:
            raise ValueError(
                f"Duplicated names found: obs_names={duplicated_obs}, "
                f"var_names={duplicated_var}. Run with make_unique=True or fix upstream."
            )
    return adata


def check_required_structure(
    adata: AnnData,
    required_layers: Sequence[str] = ("counts",),
    optional_layers: Sequence[str] = ("log1p", "scaled"),
    label_key: Optional[str] = None,
    batch_key: Optional[str] = None,
    hvg_key: str = "highly_variable",
    require_hvg: bool = False,
    check_counts_like: bool = True,
    counts_source_layer: Optional[str] = None,
    warn_missing_hvg: bool = True,
    strict: bool = False,
) -> CheckResult:
    """
    Check whether adata has the required benchmark structure.

    This function is intended to be run before method adapters such as PCA,
    t-SNE, UMAP, PHATE, PaCMAP, LocalMAP, scVI, LDVAE, CellVGAE, and scGNN.

    Parameters
    ----------
    adata
        AnnData object.
    required_layers
        Layers that must exist. Usually at least ("counts",).
    optional_layers
        Layers that are useful but can be generated later.
    label_key
        obs column for biological labels, used by ARI / silhouette.
    batch_key
        obs column for batch labels.
    hvg_key
        var column storing the HVG mask.
    require_hvg
        If True, require adata.var[hvg_key] to exist.
    check_counts_like
        If True, check whether counts layer is non-negative and count-like.
    counts_source_layer
        Optional source to validate as raw counts when adata.layers['counts']
        does not exist yet. This supports a strict pre-preprocessing audit when
        create_counts_if_missing=True and counts will be created from adata.X.
    warn_missing_hvg
        If False, a missing HVG mask is accepted because it will be created by
        the subsequent preprocessing stage.
    strict
        If True, warnings are treated as errors.

    Returns
    -------
    CheckResult
    """
    errors: list[str] = []
    warns: list[str] = []
    summary: Dict[str, Any] = {
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "layers": list(adata.layers.keys()),
        "obs_columns": list(adata.obs.columns),
        "var_columns": list(adata.var.columns),
    }

    if adata.n_obs == 0:
        errors.append("adata has zero cells.")
    if adata.n_vars == 0:
        errors.append("adata has zero genes.")
    if adata.X is None:
        errors.append("adata.X is None.")

    if adata.obs_names.duplicated().any():
        msg = f"adata.obs_names contains {int(adata.obs_names.duplicated().sum())} duplicated names."
        (errors if strict else warns).append(msg)
    if adata.var_names.duplicated().any():
        msg = f"adata.var_names contains {int(adata.var_names.duplicated().sum())} duplicated names."
        (errors if strict else warns).append(msg)

    for layer in required_layers:
        if layer not in adata.layers:
            errors.append(f"Required layer adata.layers['{layer}'] is missing.")

    for layer in optional_layers:
        if layer not in adata.layers:
            warns.append(f"Optional layer adata.layers['{layer}'] is missing and can be generated in normalize.py.")

    if label_key is not None:
        if label_key not in adata.obs:
            errors.append(f"label_key='{label_key}' not found in adata.obs.")
        else:
            n_missing = int(pd.isna(adata.obs[label_key]).sum())
            summary["label_key"] = label_key
            summary["n_label_classes"] = int(adata.obs[label_key].nunique(dropna=True))
            if n_missing > 0:
                warns.append(f"label_key='{label_key}' has {n_missing} missing values.")

    if batch_key is not None:
        if batch_key not in adata.obs:
            warns.append(f"batch_key='{batch_key}' not found in adata.obs.")
        else:
            summary["batch_key"] = batch_key
            summary["n_batches"] = int(adata.obs[batch_key].nunique(dropna=True))

    if hvg_key in adata.var:
        hvg = np.asarray(adata.var[hvg_key]).astype(bool)
        summary["hvg_key"] = hvg_key
        summary["n_hvg"] = int(hvg.sum())
        if hvg.sum() == 0:
            errors.append(f"adata.var['{hvg_key}'] exists but contains zero HVGs.")
    elif require_hvg:
        errors.append(f"adata.var['{hvg_key}'] is missing.")
    elif warn_missing_hvg:
        warns.append(f"adata.var['{hvg_key}'] is missing and can be generated in hvg.py.")

    # Matrix finite checks
    matrix_names = ["X"] + [ly for ly in required_layers + optional_layers if ly in adata.layers]
    for layer in matrix_names:
        try:
            X = _get_matrix(adata, layer)
            if _has_nan_or_inf(X):
                errors.append(f"Matrix '{layer}' contains NaN or Inf values.")
            min_val, max_val = _matrix_min_max(X)
            summary[f"{layer}_min"] = min_val
            summary[f"{layer}_max"] = max_val
        except Exception as exc:
            errors.append(f"Failed checking matrix '{layer}': {exc}")

    if check_counts_like:
        counts = None
        counts_audit_source = None
        if "counts" in adata.layers:
            counts = adata.layers["counts"]
            counts_audit_source = "counts"
        elif counts_source_layer is not None:
            try:
                counts = _get_matrix(adata, counts_source_layer)
                counts_audit_source = counts_source_layer
            except Exception as exc:
                errors.append(
                    f"Failed loading counts_source_layer='{counts_source_layer}': {exc}"
                )

        if counts is not None:
            cmin, cmax = _matrix_min_max(counts)
            summary["counts_audit_source"] = counts_audit_source
            summary["counts_min"] = cmin
            summary["counts_max"] = cmax
            summary["counts_like"] = bool(_looks_integer_count(counts))
            if cmin < 0:
                errors.append(
                    f"Counts source '{counts_audit_source}' contains negative values; "
                    "raw counts must be non-negative."
                )
            if not summary["counts_like"]:
                warns.append(
                    f"Counts source '{counts_audit_source}' does not look integer-like. "
                    "Check whether it is truly raw counts or already normalized data."
                )

    if strict and warns:
        errors.extend(warns)
        warns = []

    return CheckResult(
        passed=len(errors) == 0,
        errors=errors,
        warnings=warns,
        summary=summary,
    )


def check_embedding(
    adata: AnnData,
    obsm_key: str,
    expected_dims: Optional[int] = None,
    allow_nan: bool = False,
) -> None:
    """
    Validate a low-dimensional embedding stored in adata.obsm.

    This catches common benchmark errors such as row-number mismatch, NaN values,
    or accidentally storing a high-dimensional expression matrix as an embedding.
    """
    if obsm_key not in adata.obsm:
        raise KeyError(f"Embedding adata.obsm['{obsm_key}'] not found.")

    emb = np.asarray(adata.obsm[obsm_key])
    if emb.ndim != 2:
        raise ValueError(f"Embedding '{obsm_key}' must be 2D, got shape {emb.shape}.")
    if emb.shape[0] != adata.n_obs:
        raise ValueError(
            f"Embedding '{obsm_key}' has {emb.shape[0]} rows, "
            f"but adata has {adata.n_obs} cells."
        )
    if expected_dims is not None and emb.shape[1] != expected_dims:
        raise ValueError(
            f"Embedding '{obsm_key}' has {emb.shape[1]} dimensions, "
            f"expected {expected_dims}."
        )
    if not allow_nan and not np.isfinite(emb).all():
        raise ValueError(f"Embedding '{obsm_key}' contains NaN or Inf values.")


def print_check_report(result: CheckResult) -> None:
    """Pretty-print a CheckResult."""
    print("Passed:", result.passed)
    print("Summary:")
    for key, value in result.summary.items():
        print(f"  {key}: {value}")

    if result.warnings:
        print("\nWarnings:")
        for w in result.warnings:
            print(f"  - {w}")

    if result.errors:
        print("\nErrors:")
        for e in result.errors:
            print(f"  - {e}")
