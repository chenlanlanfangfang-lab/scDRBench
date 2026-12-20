"""
Normalization and matrix-preparation utilities for scDRBench.

This module creates the benchmark-standard input layers:

    adata.layers["counts"]  raw counts
    adata.layers["log1p"]   normalize_total + log1p expression

The benchmark no longer creates a full-gene, zero-centered ``scaled`` layer
by default. Metric reference scaling is computed from all-cell sparse HVGs
and applied only after selecting the metric sample.

It also provides helper functions for extracting method-specific matrices:
    - scVI / LDVAE: counts
    - PCA / t-SNE / PHATE / UMAP: log1p or scaled HVG expression
    - PaCMAP / LocalPaCMAP: dense numpy matrix, usually log1p HVG expression
    - CellVGAE: counts
    - scGNN: log1p HVG expression
"""

from __future__ import annotations

from typing import Optional, Literal, Union
import os

import numpy as np
import scanpy as sc
from scipy import sparse
from anndata import AnnData

from .hvg import get_hvg_mask
from .reference import build_sampled_scaled_hvg_reference


LayerName = Optional[str]


def _get_layer_or_X(adata: AnnData, layer: LayerName = None):
    """Return adata.X or a named layer."""
    if layer is None or layer == "X":
        if adata.X is None:
            raise KeyError("adata.X is None.")
        return adata.X
    if layer not in adata.layers:
        raise KeyError(f"Layer '{layer}' not found in adata.layers.")
    return adata.layers[layer]


def _as_dense(X):
    """Convert sparse matrix to dense numpy array."""
    if sparse.issparse(X):
        return X.toarray()
    return np.asarray(X)


def _copy_with_X_from_layer(adata: AnnData, layer: LayerName) -> AnnData:
    """Create a minimal temporary AnnData instead of copying every layer."""
    return AnnData(X=_get_layer_or_X(adata, layer).copy())


def ensure_counts_layer(
    adata: AnnData,
    counts_layer: str = "counts",
    source_layer: LayerName = "X",
    allow_from_noninteger: bool = False,
) -> AnnData:
    """
    Ensure adata.layers[counts_layer] exists.

    By default, this function only copies from source_layer if the source looks
    like non-negative raw counts. This prevents accidentally treating scaled
    or log-normalized data as raw counts.
    """
    if counts_layer in adata.layers:
        if not sparse.issparse(adata.layers[counts_layer]):
            adata.layers[counts_layer] = sparse.csr_matrix(adata.layers[counts_layer])
        return adata

    X = _get_layer_or_X(adata, source_layer)

    if sparse.issparse(X):
        data = X.data
        min_val = float(data.min()) if data.size else 0.0
        non_integer = data.size > 0 and not np.allclose(data, np.round(data), atol=1e-6)
    else:
        arr = np.asarray(X)
        min_val = float(np.nanmin(arr))
        non_integer = not np.allclose(arr, np.round(arr), atol=1e-6)

    if min_val < 0:
        raise ValueError(
            f"Cannot create counts layer from source_layer='{source_layer}' because it contains negative values."
        )

    if non_integer and not allow_from_noninteger:
        raise ValueError(
            f"source_layer='{source_layer}' does not look integer-like. "
            "Do not treat log-normalized or scaled data as raw counts. "
            "Set allow_from_noninteger=True only if you are certain."
        )

    counts = X.copy()
    if not sparse.issparse(counts):
        counts = sparse.csr_matrix(counts)
    adata.layers[counts_layer] = counts
    adata.uns.setdefault("preprocessing", {})
    adata.uns["preprocessing"]["counts_layer"] = {
        "counts_layer": counts_layer,
        "source_layer": source_layer,
    }
    return adata


def create_log1p_layer(
    adata: AnnData,
    counts_layer: str = "counts",
    log_layer: str = "log1p",
    target_sum: float = 1e4,
    copy: bool = False,
) -> AnnData:
    """
    Create adata.layers[log_layer] from raw counts.

    Steps:
        1. copy counts to temporary adata.X
        2. normalize_total(target_sum=1e4)
        3. log1p
        4. save to adata.layers[log_layer]
    """
    out = adata.copy() if copy else adata

    if counts_layer not in out.layers:
        raise KeyError(f"adata.layers['{counts_layer}'] is missing.")

    tmp = _copy_with_X_from_layer(out, counts_layer)
    sc.pp.normalize_total(tmp, target_sum=target_sum)
    sc.pp.log1p(tmp)

    log1p = tmp.X.copy()
    if sparse.issparse(log1p):
        log1p = log1p.tocsr()
    out.layers[log_layer] = log1p
    out.uns.setdefault("preprocessing", {})
    out.uns["preprocessing"]["log1p"] = {
        "source_layer": counts_layer,
        "target_sum": float(target_sum),
        "output_layer": log_layer,
    }
    return out


def create_scaled_layer(
    adata: AnnData,
    input_layer: str = "log1p",
    scaled_layer: str = "scaled",
    zero_center: bool = True,
    max_value: Optional[float] = 10.0,
    copy: bool = False,
) -> AnnData:
    """
    Create adata.layers[scaled_layer] from log-normalized expression.

    This is a legacy opt-in helper. The benchmark metric pipeline does not
    call it by default because zero-centering a full sparse matrix densifies it.
    """
    out = adata.copy() if copy else adata

    if input_layer not in out.layers:
        raise KeyError(
            f"adata.layers['{input_layer}'] is missing. "
            "Run create_log1p_layer() before create_scaled_layer()."
        )

    tmp = _copy_with_X_from_layer(out, input_layer)
    sc.pp.scale(tmp, zero_center=zero_center, max_value=max_value)
    out.layers[scaled_layer] = tmp.X.copy()

    out.uns.setdefault("preprocessing", {})
    out.uns["preprocessing"]["scaled"] = {
        "source_layer": input_layer,
        "output_layer": scaled_layer,
        "zero_center": bool(zero_center),
        "max_value": max_value,
    }
    return out


def prepare_standard_layers(
    adata: AnnData,
    counts_layer: str = "counts",
    log_layer: str = "log1p",
    scaled_layer: str = "scaled",
    target_sum: float = 1e4,
    create_counts_if_missing: bool = False,
    counts_source_layer: LayerName = "X",
    overwrite_log1p: bool = False,
    overwrite_scaled: bool = False,
    create_scaled: bool = False,
) -> AnnData:
    """
    Prepare sparse counts and log1p input layers for the benchmark.

    A full scaled layer is created only when ``create_scaled=True``. This
    legacy option is not used by the normal benchmark pipeline.
    """
    if counts_layer not in adata.layers:
        if create_counts_if_missing:
            ensure_counts_layer(
                adata,
                counts_layer=counts_layer,
                source_layer=counts_source_layer,
            )
        else:
            raise KeyError(
                f"adata.layers['{counts_layer}'] is missing. "
                "Raw counts are required for scVI/LDVAE/CellVGAE and for robust HVG selection."
            )
    elif not sparse.issparse(adata.layers[counts_layer]):
        adata.layers[counts_layer] = sparse.csr_matrix(adata.layers[counts_layer])

    if overwrite_log1p or log_layer not in adata.layers:
        create_log1p_layer(
            adata,
            counts_layer=counts_layer,
            log_layer=log_layer,
            target_sum=target_sum,
            copy=False,
        )
    elif not sparse.issparse(adata.layers[log_layer]):
        adata.layers[log_layer] = sparse.csr_matrix(adata.layers[log_layer])

    if create_scaled and (overwrite_scaled or scaled_layer not in adata.layers):
        create_scaled_layer(
            adata,
            input_layer=log_layer,
            scaled_layer=scaled_layer,
            zero_center=True,
            max_value=10.0,
            copy=False,
        )

    adata.uns.setdefault("preprocessing", {})
    adata.uns["preprocessing"]["standard_layers"] = {
        "counts_layer": counts_layer,
        "log_layer": log_layer,
        "scaled_layer": scaled_layer if create_scaled else None,
        "create_scaled": bool(create_scaled),
        "target_sum": float(target_sum),
    }
    return adata


def get_matrix(
    adata: AnnData,
    layer: LayerName = "log1p",
    hvg_only: bool = True,
    hvg_key: str = "highly_variable",
    dense: bool = False,
    dtype: Optional[Union[str, np.dtype]] = np.float32,
):
    """
    Extract a matrix for downstream method adapters.

    Parameters
    ----------
    layer
        "X" or a key in adata.layers.
    hvg_only
        If True, restrict columns to adata.var[hvg_key].
    dense
        If True, return a dense numpy array. Required for PaCMAP/LocalPaCMAP.
    dtype
        Convert output dtype. Use None to keep original dtype.
    """
    X = _get_layer_or_X(adata, layer)

    if hvg_only:
        mask = get_hvg_mask(adata, hvg_key=hvg_key, require=True)
        X = X[:, mask]

    if dense:
        X = _as_dense(X)

    if dtype is not None:
        X = X.astype(dtype)

    return X


def build_reference_matrix(
    adata: AnnData,
    layer: str = "log1p",
    hvg_key: str = "highly_variable",
    obs_mask: Optional[np.ndarray] = None,
    max_value: Optional[float] = 10.0,
    dense: bool = True,
    dtype: Optional[Union[str, np.dtype]] = np.float32,
):
    """
    Build the high-dimensional reference matrix X_ref for metrics.

    The all-cell HVG scaling parameters are applied only after the cell/HVG
    subset has been selected. Pass the fixed metric sample as ``obs_mask``.
    """
    if not dense:
        raise ValueError("A zero-centered reference is dense; use dense=True.")
    if obs_mask is None:
        obs_mask = np.ones(adata.n_obs, dtype=bool)
    return build_sampled_scaled_hvg_reference(
        adata,
        obs_mask=obs_mask,
        input_layer=layer,
        hvg_key=hvg_key,
        max_value=max_value,
        dtype=dtype,
    )


def get_method_input_matrix(
    adata: AnnData,
    method: str,
    hvg_key: str = "highly_variable",
    dense_for_array_methods: bool = True,
):
    """
    Return the recommended input matrix/layer for a method.

    This helper is mainly for method adapters. Deep methods that require an
    AnnData object can still use the returned layer name instead of the matrix.
    """
    method = method.lower()

    if method in {"scvi", "ldvae", "linearscvi"}:
        return {"type": "layer", "layer": "counts", "matrix": None}

    if method in {"pca", "tsne", "phate", "umap"}:
        return {
            "type": "matrix",
            "layer": "log1p",
            "matrix": get_matrix(adata, layer="log1p", hvg_only=True, hvg_key=hvg_key, dense=False),
        }

    if method in {"pacmap", "localpacmap", "localmap"}:
        return {
            "type": "matrix",
            "layer": "log1p",
            "matrix": get_matrix(
                adata,
                layer="log1p",
                hvg_only=True,
                hvg_key=hvg_key,
                dense=dense_for_array_methods,
            ),
        }

    if method == "cellvgae":
        return {"type": "layer", "layer": "counts", "matrix": None}

    if method == "scgnn":
        return {
            "type": "matrix",
            "layer": "log1p",
            "matrix": get_matrix(
                adata,
                layer="log1p",
                hvg_only=True,
                hvg_key=hvg_key,
                dense=dense_for_array_methods,
            ),
        }

    raise ValueError(f"Unknown method: {method}")


def export_matrix_npy(
    adata: AnnData,
    output_path: str,
    layer: str = "log1p",
    hvg_only: bool = True,
    hvg_key: str = "highly_variable",
    dtype: Union[str, np.dtype] = np.float32,
) -> str:
    """
    Export a dense numpy matrix for methods such as PaCMAP or LocalPaCMAP.
    """
    X = get_matrix(
        adata,
        layer=layer,
        hvg_only=hvg_only,
        hvg_key=hvg_key,
        dense=True,
        dtype=dtype,
    )
    os.makedirs(os.path.dirname(os.path.abspath(output_path)), exist_ok=True)
    np.save(output_path, X)
    return output_path
