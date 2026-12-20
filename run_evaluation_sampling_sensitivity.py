"""Re-evaluate saved scDRBench embeddings without fitting any models.

Run from the repository in the main scDRBench environment:
    python run_evaluation_sampling_sensitivity.py --input-root /data/project --dry-run
    python run_evaluation_sampling_sensitivity.py --input-root /data/project
    python run_evaluation_sampling_sensitivity.py --input-root /data/project --resume

The parent contains new_outcome_real and new_outcome_sim. Alternatively use
--real-root and/or --sim-root for individual batch roots, plus --output-root.
Layout: ROOT/{2D,20D,...,method_default}/DATASET/METHOD/[prefix_]with_embeddings.h5ad.
Use --dimensions 2D 20D to restrict the study. The shared reference is counted
once in the long table and included in both study-specific summaries.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import re
import sys
from collections import Counter
from dataclasses import dataclass
from importlib import metadata
from pathlib import Path
from typing import NamedTuple

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

try:
    from anndata.io import read_elem
except ImportError:  # anndata 0.10.8 in the paper environment
    from anndata.experimental import read_elem

from benchmark.method_params import canonical_method_name
from metrics._utils import (
    get_embedding, get_metric_sample_mask, get_stratified_sample_mask,
    resolve_label_key, valid_labeled_mask,
)
from metrics.ari import compute_ari
from metrics.emd import compute_emd
from metrics.silhouette import compute_silhouette
from metrics.trustworthiness_continuity import compute_trustworthiness_continuity
from preprocessing.hvg import get_hvg_mask
from preprocessing.reference import get_reference_scale_stats

STRUCTURE = ("pairwise_distance_spearman", "EMD", "trustworthiness", "continuity")
METRICS = (*STRUCTURE, "ARI", "silhouette")
GROUP = ["data_type", "dataset", "dimension", "actual_dimension", "method", "embedding_key"]
DIMENSION = re.compile(r"(\d+D|method_default)", re.I)
EMBEDDING = re.compile(r"X_(.+)_(\d+)D", re.I)
BASE_N = 1000
BASE_SEED = 2025
K = 30
N_INIT = 20


class Setting(NamedTuple):
    n: int
    structural: int
    silhouette: int


BASE = Setting(BASE_N, BASE_SEED, BASE_SEED)


@dataclass(frozen=True)
class Source:
    data_type: str
    dataset: str
    dimension: str
    method: str
    path: Path

    @property
    def metrics(self):
        return self.path.with_name(self.path.name[:-len("with_embeddings.h5ad")] + "metrics.csv")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-root", type=Path, help="Parent of new_outcome_real and new_outcome_sim.")
    parser.add_argument("--real-root", type=Path)
    parser.add_argument("--sim-root", type=Path)
    parser.add_argument("--output-root", type=Path, help="New directory outside all input trees.")
    parser.add_argument("--dimensions", nargs="+", help="Examples: 2D 20D or method_default. Default: all.")
    parser.add_argument("--datasets", nargs="+", help="Exact dataset directory names.")
    parser.add_argument("--methods", nargs="+", help="Example: pca umap cellvgae")
    parser.add_argument("--sizes", nargs="+", type=int, default=[500, 1000, 2000, 5000])
    parser.add_argument("--seeds", nargs="+", type=int, default=list(range(2021, 2026)))
    parser.add_argument("--seed-target", choices=["both", "structure", "silhouette"], default="both",
                        help="Which sample to vary in the seed study. The other stays at 2025.")
    parser.add_argument("--ari-seed", type=int, default=2025, help="Fixed across every setting.")
    parser.add_argument("--dry-run", action="store_true", help="Inspect layout, keys and labels. Write nothing.")
    parser.add_argument("--resume", action="store_true", help="Resume this script's matching interrupted study.")
    args = parser.parse_args()
    if args.input_root:
        if args.real_root or args.sim_root:
            parser.error("Use --input-root OR the individual roots.")
        parent = args.input_root.expanduser().resolve()
        args.real_root, args.sim_root = parent / "new_outcome_real", parent / "new_outcome_sim"
        args.output_root = args.output_root or parent / "evaluation_sampling_sensitivity"
    if not (args.real_root or args.sim_root):
        parser.error("Supply --input-root, --real-root or --sim-root.")
    if not args.output_root and not args.dry_run:
        parser.error("Specify --output-root when using individual roots.")
    if min(args.sizes) <= 2 * K:
        parser.error("Sample sizes must exceed 60 for k=30.")
    if not all(0 <= seed < 2**32 for seed in [*args.seeds, args.ari_seed]):
        parser.error("Seeds must be integers in [0, 2**32).")
    args.methods = {canonical_method_name(m) for m in args.methods or []}
    args.dimensions = {d.lower() + ("d" if d.isdigit() else "") for d in args.dimensions or []}
    return args


def design(args):
    result = [BASE]
    result.extend(Setting(n, BASE_SEED, BASE_SEED) for n in args.sizes)
    for seed in args.seeds:
        result.append(Setting(BASE_N, BASE_SEED if args.seed_target == "silhouette" else seed,
                              BASE_SEED if args.seed_target == "structure" else seed))
    return list(dict.fromkeys(result))


def discover(roots, args):
    sources = []
    identities = set()
    for kind, root in roots.items():
        if not root.is_dir():
            raise FileNotFoundError(root)
        start = len(sources)
        for dim in sorted(root.iterdir()):
            if not dim.is_dir() or not DIMENSION.fullmatch(dim.name):
                continue
            if args.dimensions and dim.name.lower() not in args.dimensions:
                continue
            group = dim.name.upper() if dim.name[0].isdigit() else "method_default"
            for folder in sorted(dim.glob("*/*")):
                if not folder.is_dir() or folder.name.startswith("."):
                    continue
                dataset = folder.parent.name
                method = canonical_method_name(folder.name)
                if args.datasets and dataset not in args.datasets:
                    continue
                if args.methods and method not in args.methods:
                    continue
                files = [p for p in folder.glob("*with_embeddings.h5ad")
                         if p.name == "with_embeddings.h5ad" or p.name.endswith("_with_embeddings.h5ad")]
                if not files and not (folder / "metrics.csv").exists() and not list(folder.glob("*_metrics.csv")):
                    continue
                if len(files) != 1:
                    raise ValueError(f"Expected one completed embedding file in {folder}, found {len(files)}.")
                ident = (kind, dataset, group, method)
                if ident in identities:
                    raise ValueError(f"Duplicate dataset/dimension/method: {ident}")
                identities.add(ident)
                sources.append(Source(*ident, files[0]))
        if len(sources) == start:
            raise ValueError(f"No matching embedding files in {root}. Check the path and filters.")
    return sources


def inspect_file(h, source):
    """Use the batch method and dimension, never every X_* key found in an input."""
    keys = []
    for name in h["obsm"]:
        match = EMBEDDING.fullmatch(name)
        if match and canonical_method_name(match[1]) == source.method:
            if source.dimension == "method_default" or f"{match[2]}D" == source.dimension:
                keys.append(name)
    if len(keys) != 1:
        raise ValueError(f"Expected one {source.method}/{source.dimension} embedding, found {keys}.")
    key = keys[0]
    width = int(EMBEDDING.fullmatch(key)[2])
    if "layers/log1p" not in h or "var/highly_variable" not in h:
        raise ValueError("Missing saved log1p layer or highly_variable column. No refitting is allowed.")
    obs = read_elem(h["obs"])
    if not obs.index.is_unique or len(obs) <= 2 * K or h[f"obsm/{key}"].shape != (len(obs), width):
        raise ValueError(f"Invalid cell IDs, sample count or embedding shape for {key}.")
    audit_key = "uns/scdrbench/input_audit/summary/label_key"
    recorded = read_elem(h[audit_key]) if audit_key in h else None
    # Resolve against the original dataset, even when every file has the same basename.
    labels = ad.AnnData(obs=obs)
    label = resolve_label_key(labels, label_key=recorded or None, data_type=source.data_type,
                              dataset_name=source.dataset.removesuffix("_qc"))
    valid_labeled_mask(labels, label)
    return key, width, obs, label


def load_source(source):
    # Load one job at a time. Skip raw, counts, graph objects and unrelated embeddings.
    with h5py.File(source.path, "r") as h:
        key, width, obs, label = inspect_file(h, source)
        var = read_elem(h["var"])
        if not var.index.is_unique:
            raise ValueError("Gene identifiers are not unique.")
        a = ad.AnnData(obs=obs, var=var, obsm={key: read_elem(h[f"obsm/{key}"])})
        a.layers["log1p"] = read_elem(h["layers/log1p"])
        for name in ("metric_reference", "metric_sampling"):
            path = "uns/preprocessing/" + name
            if path in h:
                a.uns.setdefault("preprocessing", {})[name] = read_elem(h[path])
        params_path = f"uns/dimred_params/{key}"
        params = read_elem(h[params_path]) if params_path in h else {}
        config = read_elem(h["uns/scdrbench"]) if "uns/scdrbench" in h else {}
    return a, key, width, label, params, config


def digest_text(items):
    return hashlib.sha256(json.dumps(list(items), ensure_ascii=False, separators=(",", ":")).encode()).hexdigest()


def digest_array(x):
    return hashlib.sha256(np.ascontiguousarray(x).view(np.uint8)).hexdigest()


def reference_id(a, hvg):
    """Check the actual log1p reference, not just the number of selected genes."""
    mean, std = get_reference_scale_stats(a)
    digest = hashlib.sha256()
    for array in (mean, std):
        digest.update(np.ascontiguousarray(array, dtype="<f4").tobytes())
    x = a.layers["log1p"]
    for i in range(0, a.n_obs, 512):
        block = x[i:i+512][:, hvg]
        if sparse.issparse(block):
            block = block.toarray()
        digest.update(np.ascontiguousarray(block, dtype="<f4").tobytes())
    return digest.hexdigest()


def baseline_values(source, key):
    if not source.metrics.is_file():
        return {}
    df = pd.read_csv(source.metrics, encoding="utf-8-sig")
    name = "embedding_key" if "embedding_key" in df else "method"
    df = df.loc[df[name] == key].copy()
    df["metric"] = df["metric"].replace({"distance_correlation": STRUCTURE[0]})
    if df["metric"].duplicated().any():
        raise ValueError(f"Duplicate baseline metrics in {source.metrics}")
    return df.set_index("metric")["value"].astype(float).to_dict()


def structural_scores(a, key, n, seed, mask, temp_key):
    # A fresh in-memory column makes the audited selection explicit for both calls.
    a.obs[temp_key] = mask
    try:
        options = dict(sample_obs_key=temp_key, n_sample=n, seed=seed)
        # compute_emd already returns the exact matched distance Spearman score.
        distances = compute_emd(a, key, **options)
        local = compute_trustworthiness_continuity(a, key, n_neighbors=K, **options)
        if distances["n_cells_eval"] != mask.sum() or local["n_cells_eval"] != mask.sum():
            raise RuntimeError("Structural sample size mismatch.")
        return {name: float(result[name]) for result, names in
                [(distances, STRUCTURE[:2]), (local, STRUCTURE[2:])] for name in names}
    finally:
        del a.obs[temp_key]


def evaluate(source, plan, ari_seed):
    a, key, width, label, params, config = load_source(source)
    hvg = get_hvg_mask(a)
    z = get_embedding(a, key)
    valid, y = valid_labeled_mask(a, label)
    ids = a.obs_names.to_numpy(dtype=str)
    recorded = a.uns.get("preprocessing", {}).get("metric_sampling", {})
    old_key = recorded.get("obs_key", "metric_sample_1000")
    original = baseline_values(source, key)
    temp_key = "_scdrbench_fresh_evaluation"
    while temp_key in a.obs:
        temp_key += "_"
    ident = dict(data_type=source.data_type, dataset=source.dataset, dimension=source.dimension,
                 actual_dimension=width, method=source.method, embedding_key=key)
    audit = dict(
        **ident, source_file=str(source.path), label_key=label, n_cells=a.n_obs,
        n_labeled=int(valid.sum()), n_hvg=int(hvg.sum()), model_seed=str(params.get("seed", "unknown")),
        requested_model_seed=str(config.get("model_seed", "unknown")),
        original_evaluation_seed=str(params.get("evaluation_seed", config.get("evaluation_seed", "unknown"))),
        old_mask_seed=str(recorded.get("seed", "unknown")), old_mask_key=old_key,
        old_mask_n="", old_mask_matches_reference="unavailable",
        graph_fix_applied=str(params.get("cellvgae_graph_patch_applied", "unknown")),
        cells_sha256=digest_text(ids), labeled_cells_sha256=digest_text(ids[valid]),
        labels_sha256=digest_text(y), hvg_sha256=digest_text(a.var_names[hvg]),
        reference_sha256=reference_id(a, hvg), embedding_sha256=digest_array(z),
    )
    # K-means runs once on ALL valid labels. It never receives either sampling seed.
    ari = compute_ari(a, key, label_key=label, seed=ari_seed, n_init=N_INIT)
    if ari["n_cells_used"] != audit["n_labeled"] or ari["seed"] != ari_seed:
        raise RuntimeError("Unexpected ARI settings.")
    rows, checks, structural_cache, silhouette_cache = [], [], {}, {}
    reference = {}
    for setting in plan:
        n, ss, ls = setting
        # temp_key is absent at sampling time, so an archived mask cannot take priority.
        sm = get_metric_sample_mask(a, obs_key=temp_key, n_cells=n, seed=ss)
        lm = get_stratified_sample_mask(a, label, n_cells=n, seed=ls, min_per_class=2)
        if sm.sum() != min(n, a.n_obs) or lm.sum() != min(n, int(valid.sum())):
            raise RuntimeError("Unexpected number of cells selected.")
        sid, lid = digest_text(ids[sm]), digest_text(ids[lm])
        if setting == BASE and old_key in a.obs:
            old = np.asarray(a.obs[old_key], dtype=bool)
            audit["old_mask_n"] = int(old.sum())
            audit["old_mask_matches_reference"] = "yes" if np.array_equal(sm, old) else "no"
        # Small datasets often use every cell at multiple settings.
        if sid not in structural_cache:
            structural_cache[sid] = structural_scores(a, key, n, ss, sm, temp_key)
        if lid not in silhouette_cache:
            sil = compute_silhouette(a, key, label_key=label, label_mode="true",
                                     sample_strategy="stratified", n_sample=n, seed=ls)
            if sil["n_cells_used"] != lm.sum():
                raise RuntimeError("Silhouette sample size mismatch.")
            silhouette_cache[lid] = float(sil["silhouette"])
        scores = dict(structural_cache[sid], ARI=float(ari["ARI"]), silhouette=silhouette_cache[lid])
        if not all(math.isfinite(v) for v in scores.values()):
            raise ValueError(f"Non-finite metric at {setting}: {scores}")
        if setting == BASE:
            reference = scores
            for metric in METRICS:
                previous = original.get(metric, float("nan"))
                available = math.isfinite(previous)
                status = ("unavailable" if not available else
                          "match" if math.isclose(scores[metric], previous, rel_tol=1e-6, abs_tol=1e-7)
                          else "different")
                checks.append(dict(**ident, metric=metric, original_value=previous if available else "",
                                   recomputed_value=scores[metric], comparison=status))
        study = "reference" if setting == BASE else "size" if n != BASE_N else "seed"
        counts = Counter(a.obs.loc[lm, label].astype(str))
        common = dict(**ident, study=study, requested_n=n, structural_seed=ss, silhouette_seed=ls,
                      ari_seed=ari_seed, model_seed=audit["model_seed"], n_init=N_INIT, n_neighbors=K,
                      n_cells=a.n_obs, n_labeled=audit["n_labeled"], n_structural=int(sm.sum()),
                      n_silhouette=int(lm.sum()), structural_ids_sha256=sid, silhouette_ids_sha256=lid,
                      silhouette_counts=json.dumps(counts, sort_keys=True, ensure_ascii=False))
        for metric in METRICS:
            value = scores[metric]
            delta = value - reference[metric]
            if metric == "ARI":
                used, eligible, sample_id = audit["n_labeled"], False, audit["labeled_cells_sha256"]
            elif metric == "silhouette":
                used, eligible, sample_id = int(lm.sum()), n < valid.sum(), lid
            else:
                used, eligible, sample_id = int(sm.sum()), n < a.n_obs, sid
            rows.append(dict(**common, metric=metric, value=value, actual_n=used, sampled=bool(eligible),
                             sample_ids_sha256=sample_id, reference_value=reference[metric],
                             delta=delta, oriented_delta=-delta if metric == "EMD" else delta))
    if digest_array(get_embedding(a, key)) != audit["embedding_sha256"]:
        raise RuntimeError("Embedding changed in memory.")
    return dict(audit=audit, checks=checks, rows=rows)


def atomic_write(path, writer):
    temp = path.with_name(path.name + ".partial")
    with temp.open("w", encoding="utf-8", newline="") as handle:
        writer(handle)
    os.replace(temp, path)


def write_json(path, obj):
    atomic_write(path, lambda f: json.dump(obj, f, ensure_ascii=False, indent=2, allow_nan=False))


def write_table(out, name, frame):
    atomic_write(out / name, lambda f: frame.to_csv(f, index=False))


def versions():
    result = {"python": platform.python_version()}
    for dist in ["anndata", "numpy", "pandas", "scipy", "scikit-learn", "scanpy", "POT", "h5py"]:
        try:
            result[dist] = metadata.version(dist)
        except metadata.PackageNotFoundError:
            result[dist] = "absent"
    return result


def prepare_output(out, sources, plan, args):
    # Only resume files belonging to the same plan and the same source snapshots.
    files = {}
    for src in sources:
        for path in [src.path, src.metrics]:
            if path.is_file():
                st = path.stat()
                files[str(path)] = [st.st_size, st.st_mtime_ns]
    here = Path(__file__).resolve()
    code = [here] + [file for sub in ("metrics", "preprocessing", "benchmark")
                     for file in sorted((here.parent / sub).glob("*.py"))]
    manifest = dict(settings=[s._asdict() for s in plan], ari_seed=args.ari_seed, k=K, n_init=N_INIT,
                    seed_target=args.seed_target, reference=BASE._asdict(), versions=versions(),
                    code_sha256=hashlib.sha256(b"".join(file.read_bytes() for file in code)).hexdigest(),
                    inputs=files, jobs=[[s.data_type, s.dataset, s.dimension, s.method, str(s.path)]
                                       for s in sources])
    out.mkdir(parents=True, exist_ok=True)
    target = out / "sampling_plan.json"
    if any(out.iterdir()):
        if not args.resume or not target.is_file():
            raise ValueError(f"Nonempty output: {out}. Use a new directory or --resume for this study.")
        if json.loads(target.read_text(encoding="utf-8")) != manifest:
            raise ValueError("Inputs, code, versions or plan changed. Use a new output directory.")
    else:
        write_json(target, manifest)
    (out / "checkpoints").mkdir(exist_ok=True)


def summarize(out, results, errors):
    audits = pd.DataFrame([r["audit"] for r in results])
    checks = pd.DataFrame([row for r in results for row in r["checks"]])
    frame = pd.DataFrame([row for r in results for row in r["rows"]])
    write_table(out, "errors.csv", pd.DataFrame(errors, columns=["source_file", "error"]))
    if frame.empty:
        return
    write_table(out, "embedding_audit.csv", audits)
    write_table(out, "baseline_check.csv", checks)
    write_table(out, "evaluation_sampling_metrics_long.csv", frame)
    sizes = frame.loc[frame.study != "seed"].sort_values(GROUP + ["metric", "requested_n"])
    seeds = frame.loc[frame.study != "size"].sort_values(GROUP + ["metric", "structural_seed", "silhouette_seed"])
    write_table(out, "sample_size_sensitivity.csv", sizes)
    write_table(out, "sampling_seed_metrics_long.csv", seeds)
    summary = seeds.groupby(GROUP + ["metric"], sort=False, as_index=False).agg(
        n_settings=("value", "size"), n_distinct_samples=("sample_ids_sha256", "nunique"),
        actual_n=("actual_n", "first"), reference_value=("reference_value", "first"),
        mean=("value", "mean"), sd=("value", "std"), median=("value", "median"),
        minimum=("value", "min"), maximum=("value", "max"))
    summary["range"] = summary.maximum - summary.minimum
    summary["sample_changed"] = summary.n_distinct_samples > 1
    write_table(out, "sampling_seed_summary.csv", summary)
    print("Baseline vs archived metrics:", checks.comparison.value_counts().to_dict())
    print("Stored vs regenerated masks:", audits.old_mask_matches_reference.value_counts().to_dict())
    if (checks.comparison == "different").any() or (audits.old_mask_matches_reference == "no").any():
        print("WARNING: inspect baseline_check.csv and embedding_audit.csv before interpreting changes.")


def main():
    args = parse_args()
    roots = {k: p.expanduser().resolve() for k, p in
             [("realdata", args.real_root), ("simulation", args.sim_root)] if p}
    if len(set(roots.values())) != len(roots):
        raise ValueError("Real and simulated roots must be different.")
    sources = discover(roots, args)
    plan = design(args)
    print("Embeddings by data type and dimension:", dict(Counter((s.data_type, s.dimension) for s in sources)))
    print(f"{len(sources)} files x {len(plan)} settings x 6 metrics. Fixed K-means seed: {args.ari_seed}")
    if args.dry_run:
        bad = 0
        for src in sources:
            try:
                with h5py.File(src.path, "r") as h:
                    key, _, obs, label = inspect_file(h, src)
                print(f"[OK] {src.path} | {key} | {len(obs)} cells | {label} | metrics={src.metrics.is_file()}")
            except Exception as exc:
                print(f"[ERROR] {src.path}: {exc}")
                bad += 1
        print(f"Dry run: {len(sources)-bad} inspected, {bad} errors. No metrics calculated or files written.")
        return int(bool(bad))
    out = args.output_root.expanduser().resolve()
    if any(out.is_relative_to(root) or root.is_relative_to(out) for root in roots.values()):
        raise ValueError("Choose an output directory separate from the input trees.")
    prepare_output(out, sources, plan, args)
    print("Output:", out, flush=True)
    results, errors, signatures = [], [], {}
    for i, src in enumerate(sources, 1):
        path = out / "checkpoints" / f"{i:06d}.json"
        cached = args.resume and path.is_file()
        print(f"[{i}/{len(sources)}] {'RESUME' if cached else 'EVALUATE'} {src.path}", flush=True)
        try:
            result = (json.loads(path.read_text(encoding="utf-8")) if cached
                      else evaluate(src, plan, args.ari_seed))
            audit = result["audit"]
            if len(result["rows"]) != len(plan)*len(METRICS) or audit["source_file"] != str(src.path):
                raise ValueError("Invalid checkpoint. Use a new output directory.")
            # Position-based sampling is comparable only if the cell order and annotation agree.
            signature = {field: audit[field] for field in (
                "cells_sha256", "labeled_cells_sha256", "labels_sha256", "hvg_sha256", "reference_sha256")}
            first = signatures.setdefault((src.data_type, src.dataset), signature)
            mismatch = [field for field in first if first[field] != signature[field]]
            if mismatch:
                raise ValueError(f"Dataset differs from the first embedding: {mismatch}. Check input alignment.")
            if not cached:
                write_json(path, result)
            results.append(result)
        except Exception as exc:
            print(f"[ERROR] {src.path}: {exc}", file=sys.stderr, flush=True)
            errors.append(dict(source_file=str(src.path), error=f"{type(exc).__name__}: {exc}"))
    summarize(out, results, errors)
    print(f"Completed {len(results)}/{len(sources)}. Errors: {len(errors)}.")
    if errors:
        print("INCOMPLETE: see errors.csv. Do not interpret partial results as a complete study.")
    return int(bool(errors))


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, OSError, KeyError) as error:
        raise SystemExit(f"ERROR: {error}")

