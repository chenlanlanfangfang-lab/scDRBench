# scDRBench

**Task-stratified benchmarking of dimensionality reduction for single-cell RNA sequencing.**

scDRBench provides a unified command-line workflow for preparing single-cell data,
running dimensionality reduction methods, evaluating embeddings and saving results.
Method adapters handle input conversion, external execution and embedding retrieval.
Shared cells and candidate highly variable genes support task-specific comparisons
while preserving each model's input requirements. It is a **benchmarking framework**, not a
new dimensionality-reduction algorithm. The ten-method panel comprises **PCA, t-SNE,
UMAP, PHATE, PaCMAP, LocalMAP, scVI, LDVAE, CellVGAE, and scGNN**.

The associated study compares 19 simulated conditions and four real datasets. This
release includes analysis runners, study plans, the original Splat generation script,
and the real-data retrieval/QC script with a portable export entry point. Large manuscript
matrices and generated results are separate from this source release. Public dataset
sources and input-generation commands are listed under Data availability.
The small Python example demonstrates software operation, not manuscript results.

**CellVGAE implementation:** the manuscript benchmarks use the corrected Scanpy-KNN
graph construction, which connects cells using sparse-matrix row and column indices.
The original model architecture, training code and embedding extraction are retained.
See [CellVGAE implementation and fixes](#cellvgae-implementation-and-fixes) for the
implementation details and validation scope.

## Contents

- [Repository structure](#repository-structure)
- [Installation and dependencies](#installation-and-dependencies)
  - [Configure external tools and verify your installation](#connect-the-installed-external-environments)
- [Moving to a new Linux workstation](#moving-to-a-new-linux-workstation)
- [Input data and preprocessing](#input-data-and-preprocessing)
- [Benchmarking scenarios](#benchmarking-scenarios)
- [Quick start](#quick-start)
- [Running selected methods](#running-selected-methods)
- [Batch benchmarking](#batch-benchmarking)
- [Seed stability analysis](#seed-stability-analysis)
- [Hyperparameter sensitivity analysis](#hyperparameter-sensitivity-analysis)
- [Metrics extraction](#metrics-extraction)
- [Visualization and figure reproduction](#visualization-and-figure-reproduction)
- [Evaluation metrics](#evaluation-metrics)
- [Reproducibility and resource measurements](#reproducibility-and-resource-measurements)
- [Expected outputs](#expected-outputs)
- [CellVGAE implementation and fixes](#cellvgae-implementation-and-fixes)
- [Troubleshooting](#troubleshooting)
- [Data availability](#data-availability)
- [Citation and license](#citation-and-license)

## Repository structure

The project retains its script-oriented layout so existing imports and external launchers
continue to work. Run commands with the repository root as the working directory.
This release is not an installable `scdrbench` Python distribution; do not use `pip install -e .`.

```text
scDRBench/
├── README.md
├── LICENSE
├── THIRD_PARTY_NOTICES.md
├── repository_validation.md
├── cli.py                              # run/evaluate/summarize/plot/doctor
├── dimension_policy.py                 # task-independent dimension validation/defaults
├── doctor.py                           # import and external API diagnostics
├── run_batch_scdrbench.sh               # dataset × dimension × method processes
├── run_seed_stability.py                # fixed-evaluation, varying-model-seed study
├── run_hyperparameter_sensitivity.py    # one-factor-at-a-time (OFAT) study
├── extract_all_metrics.py               # merge batch/direct CLI metric CSVs
├── plot_scdrbench_nature_styles.py       # publication figure CLI
├── requirements*.txt                   # separate main and external environment recipes
├── external_tools.example.json         # template; local paths stay out of Git
├── benchmark/                          # orchestration, params, summaries, resources
├── methods/                            # ten method adapters and external helpers
├── preprocessing/                      # input audit, counts/log1p/HVGs/reference/sample
├── metrics/                            # six metrics and shared evaluation utilities
├── io/                                 # file helpers; dynamically loaded where needed
├── visualization/                      # CLI embedding/metric plots and sensitivity plots
├── scripts/                            # environment setup/capture and analysis utilities
├── configs/                            # full seed/OFAT plans and paper filename mapping
├── environments/main.yml               # Python 3.10 main Conda recipe
├── environment-locks/                  # historical Linux environment evidence
├── reproducibility/original_R/         # paper R sources; comments translated where needed
├── examples/                           # toy generator and runnable toy study plans
├── tests/                              # existing regressions and extraction IO test
├── docs/                               # detailed figures, provenance and audit evidence
└── scGNN-master/                       # vendored source; original LICENCE retained
```

Historical packaging inventories and detailed run logs are kept outside this source
tree in a maintainer archive; see [archived audit materials](docs/release_audit_archive.md).
The optional `io/read.py` utilities support other
formats, but the benchmark CLI itself reads AnnData `.h5ad` files.

## Installation and dependencies

For verification results, legacy wheel details and an offline scGNN alternative, see
[environment setup](docs/environments.md). DCA is not registered in this release.

### Choose environments for the methods you need

Start with [the main environment](#install-the-main-environment). It runs PCA,
t-SNE, UMAP, PHATE, PaCMAP and LocalMAP. Use `localpacmap` for LocalMAP on the
command line. If you only need these six methods, the main environment is sufficient.

For additional methods, install the corresponding environments **separately**.

| Additional methods | Conda environment | Installation |
|---|---|---|
| scVI and LDVAE | `scvi_env` (shared) | [Install scVI and LDVAE](#install-scvi-and-ldvae-together) |
| CellVGAE | `cellvgae_env` | [Install CellVGAE](#install-cellvgae) |
| scGNN | `scgnn_env` | [Install scGNN](#install-scgnn) |

**For all ten methods**, install the main environment and all three external
environments, then [configure their paths once](#connect-the-installed-external-environments).
Run scDRBench from `scDRBench_env`. It launches each external interpreter for you.

For an existing installation, see [Moving to a new Linux workstation](#moving-to-a-new-linux-workstation).

### Obtain the repository and check the platform

These instructions target **Linux x86-64** with Bash, Git and Conda. Linux also supplies
the `/proc` interfaces used for process-tree memory monitoring. Batch resource measurements
require GNU time, normally `/usr/bin/time`.

Install [Miniforge](https://github.com/conda-forge/miniforge) or
[Miniconda](https://www.anaconda.com/docs/getting-started/miniconda/install#linux)
if Conda is not available. After installation, open a Conda-enabled Bash terminal.

```bash
uname -s
uname -m
conda --version
git --version
```

The first two commands should report `Linux` and `x86_64`. Clone the repository:

```bash
git clone https://github.com/chenlanlanfangfang-lab/scDRBench.git scDRBench
cd scDRBench
export SCDRBENCH_ROOT="$PWD"
export SCGNN_ROOT="$SCDRBENCH_ROOT/scGNN-master"
```

If you downloaded a ZIP, open the extracted directory containing `cli.py` and
run the two `export` commands above. Run the following check from that directory.

```bash
for file in cli.py scripts/configure_external_tools.py tests/smoke_methods.py \
            scGNN-master/scGNN.py scGNN-master/util_function.py
do
  if test -f "$file"; then
    echo "[PASS] $file"
  else
    echo "[MISSING] $file"
  fi
done
```

Each file should be at the path shown. If a required file is missing, check the
extracted folder and repository version before continuing. The two files under
`scGNN-master/` are needed only for scGNN. Run the commands below from the
repository root using `python cli.py`.

### Install the main environment

Use Bash on Linux x86-64 from the repository root. The recorded Python is 3.10.20.
The PyPI build of Annoy 1.17.3 needs a working C++ compiler on Linux. On clusters,
load the compiler module first. Use glibc 2.28 or later for the current CPU Torch
wheels. The captured node used glibc 2.34. Keep packages from other Python
installations off the import path.

```bash
export PYTHONNOUSERSITE=1 PYTHONUTF8=1
unset PYTHONPATH
conda create -n scDRBench_env -c conda-forge python=3.10.20 pip -y
conda activate scDRBench_env
python -m pip install -c environment-locks/main-pip-freeze.txt -r requirements.txt
python -m pip check
python cli.py doctor --methods ""
python tests/smoke_test.py
```

If you lack a compiler, install the matching binary with
`conda install -n scDRBench_env -c conda-forge python-annoy=1.17.3` before pip.
The optional `conda env create -f environments/main.yml` creates a Python 3.10
environment with the same direct pins but allows transitive dependencies to vary.
For closer agreement with the snapshot, use the constrained command above.
The `[WARN] external.config` message about a missing local file is expected
before the external tools are configured. If you only need the six main methods,
continue to [Quick start](#quick-start) once the PCA smoke test passes.

### Install scVI and LDVAE together

Both adapters require the same interpreter. The CPU command selects a CPU wheel
explicitly. pip uses the historical versions as constraints, so CUDA packages in
the inventory are not requested by the CPU recipe.

```bash
conda create -n scvi_env -c conda-forge python=3.10.20 pip -y
conda run -n scvi_env python -m pip install -f https://download.pytorch.org/whl/cpu/torch/ "torch==2.13.0+cpu" -r requirements-scvi.txt
conda run -n scvi_env python -m pip check
conda run -n scvi_env python -c 'import torch, scvi, anndata; from scvi.model import SCVI, LinearSCVI; print(scvi.__version__, torch.__version__, torch.version.cuda, torch.cuda.is_available())'
```

### Install CellVGAE

The CPU recipe requires Torch 2.9.0+cpu, PyG 2.8.0.post1, the matching
`+pt29cpu` extensions, SciPy 1.13.1 and CellVGAE 0.0.1b4. The requirements
file points pip to the [Torch CPU wheels](https://download.pytorch.org/whl/cpu/torch/)
and [PyG wheels](https://data.pyg.org/whl/torch-2.9.0+cpu.html). It requires
binary packages and resolves the CLI dependencies, including FAISS.

```bash
conda create -n cellvgae_env -c conda-forge python=3.10.20 pip -y
conda run -n cellvgae_env python -m pip install -r requirements-cellvgae.txt
conda run -n cellvgae_env python -m pip check
conda run -n cellvgae_env python -c 'import torch, torch_scatter, torch_sparse, torch_geometric, faiss, cellvgae; print(torch.__version__, torch.version.cuda, torch.cuda.is_available())'
conda run -n cellvgae_env python methods/_run_cellvgae_seeded.py --check
```

Use `cli.py run` for training. The framework applies the KNN Scanpy graph correction
at runtime. Calling `python -m cellvgae` directly bypasses it. See
[the correction notes](docs/CellVGAE_fixes.md). Keep the CPU and CUDA builds separate.

### Install scGNN

Use Linux x86-64. The bundled code imports the Unix `resource` module.
The first command restores **only the Conda base**. If you already created this
environment and saw `No module named 'numpy'`, start at step 2.

```bash
# 1. Restore the Python 3.6.8 base once.
conda create -n scgnn_env --file environment-locks/scgnn-conda-explicit.txt -y

# 2. Install the recorded pip packages, including NumPy and Torch.
conda run -n scgnn_env python -c 'import sys; print(sys.executable, sys.version); assert sys.version_info[:3] == (3, 6, 8)'
conda run -n scgnn_env python -m pip install --index-url https://pypi.org/simple -r requirements-scgnn.txt
conda run -n scgnn_env python -m pip check
conda run -n scgnn_env python -c 'import numpy, scipy, pandas, sklearn, networkx, torch, igraph, umap, numba, munkres, seaborn, tqdm; print(numpy.__version__, scipy.__version__, torch.__version__, torch.version.cuda)'
conda run -n scgnn_env python "$PWD/scGNN-master/scGNN.py" --help
```

`requirements-scgnn.txt` includes all 30 entries in the read-only historical
freeze. It keeps Torch 1.10.2, NumPy 1.19.5, SciPy 1.5.4, scikit-learn 0.24.2
and python-igraph 0.8.3. Keep pip 21.2.2, setuptools 58.0.4 and wheel 0.37.1.
PyPI distributes UMAP 0.3.10 as a pure Python source archive. A global
`--only-binary=:all:` will block that package. The vendored upstream
`scGNN-master/requirements.txt` has different versions. The 128D adapter uses
the Python embedding entry point and does not invoke the upstream R preprocessing.

Continue with interpreter configuration, doctor and the small run below.

### Connect the installed external environments

Using only the six main methods? Go directly to [Quick start](#quick-start).

**Choose one setup for this computer.** Each successful configuration command
writes a complete `external_tools.local.json`. Running a second option replaces
the first, so include every external environment you want to keep. Back up any
manual edits before regenerating the file.

From the repository root, activate the main environment.

```bash
conda activate scDRBench_env
```

#### All ten methods

Use this option if you installed `scvi_env`, `cellvgae_env` and `scgnn_env` under
those names. The script looks them up in Conda and uses the bundled
`scGNN-master/` directory by default.

**1. Generate the configuration once.**

```bash
python scripts/configure_external_tools.py
```

Wait for `Wrote:` followed by the path to `external_tools.local.json`.
If an environment is missing, check `conda env list` or choose a partial setup below.

**2. Verify the installation.**

```bash
python cli.py doctor --methods "scvi ldvae cellvgae scgnn" --external-config external_tools.local.json --strict &&
python tests/smoke_methods.py --methods pca tsne umap phate pacmap localpacmap scvi ldvae cellvgae scgnn --external-config external_tools.local.json
```

After the tests pass, skip the partial setups and continue to [Quick start](#quick-start).

#### Selected external environments

Expand **one** matching option. Each block writes the configuration and then
tests the selected external methods. An empty name (`""`) disables that
environment. The other names use the defaults above. If you use custom names, add the relevant flags to the first command, for
example `--scvi-env my_scvi`, `--cellvgae-env my_cellvgae` or `--scgnn-env my_scgnn`.

<details>
<summary>scVI and LDVAE only</summary>

```bash
python scripts/configure_external_tools.py --cellvgae-env "" --scgnn-env "" &&
python cli.py doctor --methods "scvi ldvae" --external-config external_tools.local.json --strict &&
python tests/smoke_methods.py --methods scvi ldvae --external-config external_tools.local.json
```

</details>

<details>
<summary>CellVGAE only</summary>

```bash
python scripts/configure_external_tools.py --scvi-env "" --scgnn-env "" &&
python cli.py doctor --methods "cellvgae" --external-config external_tools.local.json --strict &&
python tests/smoke_methods.py --methods cellvgae --external-config external_tools.local.json
```

</details>

<details>
<summary>scGNN only</summary>

```bash
python scripts/configure_external_tools.py --scvi-env "" --cellvgae-env "" &&
python cli.py doctor --methods "scgnn" --external-config external_tools.local.json --strict &&
python tests/smoke_methods.py --methods scgnn --external-config external_tools.local.json
```

</details>

<details>
<summary>scVI, LDVAE and CellVGAE</summary>

```bash
python scripts/configure_external_tools.py --scgnn-env "" &&
python cli.py doctor --methods "scvi ldvae cellvgae" --external-config external_tools.local.json --strict &&
python tests/smoke_methods.py --methods scvi ldvae cellvgae --external-config external_tools.local.json
```

</details>

<details>
<summary>scVI, LDVAE and scGNN</summary>

```bash
python scripts/configure_external_tools.py --cellvgae-env "" &&
python cli.py doctor --methods "scvi ldvae scgnn" --external-config external_tools.local.json --strict &&
python tests/smoke_methods.py --methods scvi ldvae scgnn --external-config external_tools.local.json
```

</details>

<details>
<summary>CellVGAE and scGNN</summary>

```bash
python scripts/configure_external_tools.py --scvi-env "" &&
python cli.py doctor --methods "cellvgae scgnn" --external-config external_tools.local.json --strict &&
python tests/smoke_methods.py --methods cellvgae scgnn --external-config external_tools.local.json
```

</details>

#### Check the results and reuse the configuration

- `doctor` checks the main packages, adapter interfaces and selected external
  paths and imports. With `--strict`, any warning or failure stops the command chain.
- The smoke test runs each listed method on 160 synthetic cells with 100 HVGs
  and a 100-cell evaluation sample. Look for one `PASS` per method. The checks
  cover embedding dimensions, six finite metrics, parameters, resource records
  and the CellVGAE graph correction where applicable. Each run creates a new
  directory under `results/`.
- Reuse the JSON file for new datasets, dimensions and seeds, including after
  reopening the terminal. Regenerate it when you move to a new server, change
  interpreter or scGNN paths, or add or remove an external environment.

Keep `external_tools.local.json` private to the workstation. For non-Conda
installations, copy `external_tools.example.json` to this filename and set
the relevant `python` and `dir` entries to absolute paths. For a custom scGNN
source directory, pass `--scgnn-dir /absolute/path/to/scGNN-master` to the
configuration command. Use absolute input and output paths for scGNN because
its child process runs in the source directory.

At run time, explicit interpreter flags such as `--scvi-python` override configured
interpreter paths. Config files are searched in this order: `--external-config`,
`SCDRBENCH_EXTERNAL_CONFIG`, repository/current-directory `external_tools.local.json`,
then legacy `external_tools.json`. Environment variables or the active runtime are
fallbacks for method settings not supplied by the selected config. An explicitly
selected missing config is an error.

To use this file for batch commands in the current shell, set the following variable.

```bash
export SCDRBENCH_EXTERNAL_CONFIG="$SCDRBENCH_ROOT/external_tools.local.json"
```

For VS Code, open the `scDRBench` directory and select the interpreter belonging to
`scDRBench_env`. Keep the main environment active for all CLI commands; the adapters
launch external Python executables automatically, so manual environment switching
between methods is unnecessary.

### CPU and GPU execution

`cli.py run` defaults to `--compute-mode cpu`; the manuscript batch and study plans
use `auto`. CPU examples in this README are installation checks, not substitutions
for the paper's runtime experiment settings. The generated scGNN configuration sets
`cuda_visible_devices` to an empty string, so that family remains CPU-based unless
you explicitly change its device setting.

For an external environment that should use a GPU, inspect its PyTorch runtime:

```bash
nvidia-smi
conda run -n scvi_env python -c 'import torch; print("PyTorch", torch.__version__); print("CUDA build", torch.version.cuda); print("CUDA available", torch.cuda.is_available())'
```

Run the second command only for environments you installed; use `cellvgae_env` to
inspect CellVGAE. A CUDA build string does not establish GPU availability. CPU
PyTorch correctly reports no CUDA build and `CUDA available: False`. Use a matching
GPU build and compatible driver before selecting GPU execution; the CellVGAE CPU
recipe must not be combined with CUDA PyG wheels.

### Recorded environments and verification scope

| Environment | Recorded Python | Recorded key packages |
|---|---|---|
| Main | 3.10.20 | Main scientific pins listed above |
| scVI / LDVAE | 3.10.20 | scvi-tools 1.3.3; torch 2.13.0; NumPy 2.2.6; SciPy 1.15.3; AnnData 0.11.4 |
| CellVGAE | 3.10.20 | cellvgae 0.0.1b4; torch 2.9.0+cpu; torch-geometric 2.8.0.post1; NumPy 2.2.6; SciPy 1.13.1 |
| scGNN | 3.6.8 | torch 1.10.2; NumPy 1.19.5; SciPy 1.5.4; scikit-learn 0.24.2; networkx 2.5.1 |

These versions come from `environment-locks`, which records an environment capture;
individual manuscript runs are traced through their own parameter and resource logs.
The historical scVI freeze includes CUDA 13 packages but does not retain the Torch
wheel suffix or installation index. Fresh CPU installation and recorded CUDA-stack
restoration are therefore described separately.

The repository's release validation includes a Windows scientific-core workflow and
small PCA/t-SNE, metric, plotting, seed and parameter tests. It does not constitute a
fresh installation/training test of every Linux external environment. Check imports,
run `doctor` for the selected methods, and complete a small actual embedding run on
the target workstation before launching a large study. See
[repository validation](repository_validation.md) and [environment records](docs/environments.md).

## Moving to a new Linux workstation

Use this route when scDRBench already runs on another workstation and you want to
restore that installation. Preserve the working source and package records, restore
only the environments needed for your method selection, and regenerate machine-local
paths. Conda explicit files target a particular operating system and architecture;
see the [Conda environment documentation](https://docs.conda.io/projects/conda/en/stable/user-guide/tasks/manage-environments.html).

### Prepare the working installation on the old workstation

Activate its main environment, enter the working repository and capture fresh records
to a new directory. Environment names and absolute paths can differ between workstations.

```bash
conda activate scDRBench_env
cd /absolute/path/to/scDRBench
export SCDRBENCH_ROOT="$PWD"
python scripts/capture_environment.py --external-config external_tools.local.json --output results/environment_old
```

For a main-only installation without a local config, omit `--external-config`. The
capture script records the active main interpreter and the external interpreters
specified in the local config; LDVAE is recorded as sharing the scVI environment.
Inspect `results/environment_old/manifest.json`, including both Python and package-export
return codes, and retain the source commit or source-file checksums with the capture.

The current script uses `pip freeze --all`. If a freeze file contains `@ file://...`
or an editable local path, copy that package's source or regenerate a portable package
inventory on the **old** workstation while it is still available. For example:

```bash
conda run -n scDRBench_env python -m pip list --format=freeze > results/environment_old/main-portable-list.txt
conda run -n scvi_env python -m pip list --format=freeze > results/environment_old/scvi-portable-list.txt
```

Run the corresponding export for `cellvgae_env` or `scgnn_env` only if installed.
These lists are separate inspection copies. Keep the original capture intact.
Retain custom source packages separately: a version list alone cannot reconstruct
unpublished local modifications.

Copy the complete working `scDRBench` source, `scGNN-master`, environment records and
the required input data to the new workstation. Existing large datasets and results
are not part of a Git clone and must be transferred separately. For example, from
the old workstation, after replacing the SSH user, host and destination:

```bash
rsync -av --exclude='.git/' "$SCDRBENCH_ROOT/" USER@NEW_HOST:/absolute/path/to/scDRBench/
```

If you clone a clean repository instead, check out the source revision corresponding
to the working installation and copy the environment capture and input data separately.
Keep old scientific results in their own directories when validating new runs.

### Restore the main and selected external environments

Use Bash on Linux x86-64 from the repository root. For a clean install or an
unavailable URL, see the [installation guide](docs/environments.md). For a
migration, use a new name for each environment already present. Substitute those
names consistently in the commands and configuration.

```bash
export SCDRBENCH_ROOT="$PWD" SCGNN_ROOT="$PWD/scGNN-master"
export RESTORE_DIR="$PWD/environment-locks"
# For your own capture, set RESTORE_DIR to that new directory instead.
ls "$RESTORE_DIR"
grep -nE 'file://|^-e ' "$RESTORE_DIR"/*-pip-freeze.txt || true
```

Resolve any local-source references before installing. Use these pairs for the
**shipped inventories**. Run each pair only for an environment you need. Conda
explicit restores a base. The second step installs the pip-managed scientific stack.

```bash
conda create -n scDRBench_env --file "$RESTORE_DIR/main-conda-explicit.txt" -y
conda run -n scDRBench_env python -m pip install -r "$RESTORE_DIR/main-pip-freeze.txt"
conda run -n scDRBench_env python -m pip check
```

```bash
conda create -n scgnn_env --file "$RESTORE_DIR/scgnn-conda-explicit.txt" -y
conda run -n scgnn_env python -m pip install --index-url https://pypi.org/simple -r "$RESTORE_DIR/scgnn-pip-freeze.txt"
conda run -n scgnn_env python -m pip check
conda run -n scgnn_env python "$PWD/scGNN-master/scGNN.py" --help
```

```bash
conda create -n cellvgae_env --file "$RESTORE_DIR/cellvgae-conda-explicit.txt" -y
conda run -n cellvgae_env python -m pip install --only-binary=:all: -f https://download.pytorch.org/whl/cpu/torch/ -f https://data.pyg.org/whl/torch-2.9.0+cpu.html -r "$RESTORE_DIR/cellvgae-pip-freeze.txt"
conda run -n cellvgae_env python -m pip check
conda run -n cellvgae_env python methods/_run_cellvgae_seeded.py --check
```

The shipped scVI snapshot includes NVIDIA CUDA 13 packages. Its original Torch
index is unknown. The following is a **candidate Linux CUDA-stack reconstruction**
using PyPI's 2.13.0 distribution and the recorded CUDA dependencies. Validate the
driver and PyTorch device separately. For CPU use the fresh scVI recipe instead.

```bash
conda create -n scvi_env --file "$RESTORE_DIR/scvi-conda-explicit.txt" -y
conda run -n scvi_env python -m pip install --index-url https://pypi.org/simple -r "$RESTORE_DIR/scvi-pip-freeze.txt"
conda run -n scvi_env python -m pip check
nvidia-smi
conda run -n scvi_env python -c 'import torch; from scvi.model import SCVI, LinearSCVI; print(torch.__version__, torch.version.cuda, torch.cuda.is_available()); assert torch.cuda.is_available()'
```

For a private capture use its own build indexes, version suffixes, device settings
and custom sources. Review its manifest for shared interpreters and failed exports.
Never substitute a CPU stack for a CUDA run without recording the change.

### Regenerate paths and validate the new workstation

Return to the repository root on the new workstation and activate the restored
main environment.

```bash
cd "$SCDRBENCH_ROOT"
conda activate scDRBench_env
```

- **Main environment only** — run `python cli.py doctor --methods ""` followed by
  `python tests/smoke_test.py`.
- **With external environments** — [choose one setup](#connect-the-installed-external-environments)
  to generate paths on the new workstation and test the installed methods.
  Use the environment names you chose during restoration.

Save new records after verification, keeping the old capture:

```bash
python scripts/capture_environment.py --external-config external_tools.local.json --output results/environment_new
```

Main-only users omit `--external-config`. Also record actual hardware, CPU/RAM
allocation, thread settings and the CUDA diagnostics for each relevant environment.
Use persistent output storage and a fresh run directory. Import checks alone do not
test training; matching package versions does not establish equality of all numerical
outputs or runtimes across hardware.

## Input data and preprocessing

Each input is a cells × genes AnnData file, normally `.h5ad`. The Bash runner also
discovers `.h5ad.h5`; both are read with `scanpy.read_h5ad`.

- `.X` must exist and be finite. Cell and gene names must be unique.
- `layers['counts']` must contain finite, nonnegative, integer-like raw counts.
  If absent, `--create-counts-if-missing` copies `.X` only after a count-like audit.
  It cannot recover raw counts from normalized expression.
- Supply reference labels using `--label-key`, with one nonmissing label per cell.
  The strict run audit rejects missing labels in the selected column. Low-level metric
  helpers can mask missing labels, but this does not override the strict run entry point.
- Labels are evaluation references, not inputs used to train the ten embeddings.
  Without resolvable labels the evaluator omits ARI/silhouette; absence is not success
  for a six-metric comparison. Inspect the metric rows rather than only the process exit code.
- There is no automatic NaN imputation or cell/gene quality-control filtering in `cli.py run`.
  Provide quality-controlled input and retain your filtering provenance.

The shared pipeline selects 2,000 HVGs by default from counts with Scanpy `seurat_v3`.
It normalizes counts to a target sum of 10,000 per cell and applies `log1p` when creating
`layers['log1p']`. **An existing log1p layer is preserved**, not recomputed; verify it
follows the intended normalization. If scikit-misc is missing, the current code warns
and falls back to Seurat dispersion-based HVGs; install scikit-misc for the intended
seurat_v3 recipe. The stored requested flavor alone does not prove the fallback did not occur.

| Method | Actual benchmark input |
|---|---|
| PCA, t-SNE, UMAP, PHATE, PaCMAP, LocalMAP | shared log1p HVG expression; adapters may densify |
| scVI, LDVAE | shared HVG raw counts; scvi-tools modeling |
| CellVGAE | dense raw-count HVG AnnData; upstream raw-count normalization/HVG/KHVG preparation retained |
| scGNN | log1p HVG expression exported as genes × cells CSV; `--quickmode --nonsparseMode` |

`--batch-key` affects HVG selection. In `--mode benchmark` it is not passed as a batch
covariate to scVI/LDVAE. In `--mode tool` it is passed to those models; PHATE also changes
from `n_pca=None` to `n_pca=100`. These modes answer different questions.

Known real-data filename mappings are BunisHSPC → `labels`, ZeiselBrain → `level1class`,
BacherTCell → `new_cluster_names`, and ZilionisLung → `Major.cell.type`; `_seurat` suffixes
are recognized. Simulation labels default to `Group` when available. An explicit label
column is recommended, especially for renamed files.

## Benchmarking scenarios

The manuscript uses `--mode benchmark`, up to 2,000 candidate HVGs and an evaluation
sample of up to 1,000 cells. Evaluation sampling and K-means use seed 2025. Main batch
and supplied study plans use `--compute-mode auto`; model-seed stability uses five
seeds, and OFAT varies one parameter at a time. The task-specific method sets are:

| Comparison | Methods | Output dimensionality |
|---|---|---|
| 2D representation | PCA, t-SNE, UMAP, PHATE, PaCMAP, LocalMAP, scVI, LDVAE, CellVGAE | explicit `--dims 2` |
| Unified multidimensional representation | PCA, UMAP, scVI, LDVAE, CellVGAE | explicit `--dims 20` |
| Dimension sensitivity | the same five representation methods | explicit 20, 32 and 50, analyzed separately |
| Method-specific configurations | all ten | omit `--dims`; see defaults below |

The nine 2D methods can directly generate 2D embeddings. The study evaluates t-SNE,
PHATE, PaCMAP and LocalMAP for visualisation, while the five-method multidimensional
set reflects analytical use and computational feasibility. UMAP enters both tasks.
These are study comparison choices, not a claim that all other methods lack
higher-dimensional implementations.

**scGNN does not participate in the 2D or unified 20D/32D/50D comparisons.** The dimension
policy rejects any request other than its native 128D. Explicit dimensions apply to
every selected method, so a combined `--methods "... scgnn" --dims 2` is invalid.

Method-specific defaults are PCA 50D, t-SNE/UMAP/PHATE/PaCMAP/LocalMAP 2D,
scVI/LDVAE 10D, CellVGAE 50D and scGNN 128D. PCA reduces its default to
`min(n_cells, n_selected_features) - 1` when needed. Method-specific results reflect
method–dimension combinations and are not interchangeable with matched-dimensional results.

### Entry-point defaults and explicit method selection

The two entry points currently have different defaults when no method list is supplied:

| Entry point | Default count | Default methods |
|---|---:|---|
| Command line: `python cli.py run ...` with `--methods` omitted | 7 | PCA, t-SNE, PHATE, UMAP, PaCMAP, scVI, LDVAE |
| Python API: `run_benchmark(...)` with `methods` omitted | 8 | The same seven methods plus LocalMAP |

These are existing interface defaults, not the complete ten-method panel or a
task-specific comparison design. An explicit method list overrides either default.
Use explicit lists for the 2D, matched-dimensional and method-specific comparisons.
To select all ten methods at their method-specific dimensions, use
`--methods "pca tsne umap phate pacmap localpacmap scvi ldvae cellvgae scgnn"`
and omit `--dims`; the external method environments must be configured first.
This documentation clarification does not change either entry point's defaults.

`--metrics` defaults to four metrics. The examples explicitly request all six using
the combined `trustworthiness_continuity` token.

## Quick start

Install and activate the main environment. These commands use only PCA for the smallest
end-to-end workflow. Run them in a new output location; the direct CLI can overwrite outputs.

```bash
# 1. Create a small, labeled raw-count fixture (160 cells × 300 genes).
python examples/make_example_data.py --output data/example/Cells_160.h5ad

# 2. Run the benchmark in the layout understood by the metrics extractor.
python cli.py run --input data/example/Cells_160.h5ad --output results/demo/2D/Cells_160/pca --methods pca --dims 2 --data-type simulation --label-key Group --hvg 100 --metric-sample 100 --seed 2025 --evaluation-seed 2025 --mode benchmark --compute-mode cpu --metrics "pairwise_distance_spearman EMD ARI silhouette trustworthiness_continuity"

# 3. Inspect metrics and per-method parameters/resources.
python -c "import pandas as pd; print(pd.read_csv('results/demo/2D/Cells_160/pca/Cells_160_metrics.csv')[['metric','value']].to_string(index=False))"

# 4. Merge the result using the publication extractor CLI.
python extract_all_metrics.py --roots results/demo

# 5. Generate a raw-value example figure (SVG, PDF and PNG).
python plot_scdrbench_nature_styles.py --input-root results/demo/Outcome_metrics --output-dir figures/demo --analysis-type performance --data-type simulated --figures raw_2d --write-source-data
```

Expected exports include `figures/demo/candidate_2_2D_raw_metric_panels.svg` and companion
PDF/PNG files. A single-method example is an IO/operation demonstration: its rank scores
cannot establish superiority. For a small multi-method example, additionally run the same
CLI command with `--methods tsne` and `--output results/demo/2D/Cells_160/tsne`, then extract
again. The toy fixture has enough cells for the fixed neighborhood setting `k=30`.

For small seed and hyperparameter demonstrations using the same fixture:

```bash
python run_seed_stability.py --config examples/seed_stability.toy.json --input-dir data/example --output-root results/toy_seeds_plan --dry-run
python run_seed_stability.py --config examples/seed_stability.toy.json --input-dir data/example --output-root results/toy_seeds
python run_hyperparameter_sensitivity.py --config examples/hyperparameter_sensitivity.toy.json --input-dir data/example --output-root results/toy_hp_plan --dry-run
python run_hyperparameter_sensitivity.py --config examples/hyperparameter_sensitivity.toy.json --input-dir data/example --output-root results/toy_hp
```

These are separate toy plans, not changes to manuscript parameters. The publication
stability plotting functions enforce the three paper dataset IDs and five paper seeds;
they do not accept arbitrary toy dataset IDs. Inspect the toy summary CSVs directly.
The publication hyperparameter profile plot likewise requires the five prescribed paper
datasets; inspect toy HP summary CSVs directly rather than passing them to that plot mode.

## Running selected methods

All commands below run from **`scDRBench_env`**, including commands for external
methods. Use a quoted, space-separated list such as `--methods "pca umap scvi"`;
the framework dispatches each method to the appropriate environment. Explicit method
selection avoids the CLI defaults invoking external methods you did not install.

After the quick start has created `data/example/Cells_160.h5ad`, define shared arguments
in the same Bash session:

```bash
conda activate scDRBench_env
cd "$SCDRBENCH_ROOT"
COMMON_ARGS=(
  --input "$PWD/data/example/Cells_160.h5ad"
  --data-type simulation --label-key Group
  --hvg 100 --metric-sample 100
  --seed 2025 --evaluation-seed 2025
  --mode benchmark --compute-mode cpu
  --metrics "pairwise_distance_spearman EMD ARI silhouette trustworthiness_continuity"
)
```

These small checks use 100 HVGs and 100 evaluation cells. The manuscript uses up to
2,000 HVGs and 1,000 evaluation cells; its full dataset and study settings are described
in the sections below. Use a fresh output directory for each new experiment.

| Example selection | Environments to install | Example output dimensions |
|---|---|---|
| PCA alone | Main | 2D or 20D |
| PCA, UMAP, PaCMAP and LocalMAP | Main | 2D |
| scVI and LDVAE | Main + scVI | 20D |
| CellVGAE alone | Main + CellVGAE | 2D or 20D |
| PCA, UMAP, scVI, LDVAE and CellVGAE | Main + scVI + CellVGAE | Unified 20D, 32D or 50D |
| scGNN alone | Main + scGNN | 128D |
| All ten | Main + all three external environments | Omit `--dims` for method-specific outputs |

Run only the examples corresponding to your installed environments:

```bash
# One method in the main environment.
python cli.py run "${COMMON_ARGS[@]}" --methods pca --dims 20 --output results/selected/pca_20D

# Several main-environment methods in one command.
python cli.py run "${COMMON_ARGS[@]}" --methods "pca umap pacmap localpacmap" --dims 2 --output results/selected/visualisation_2D

# Two methods sharing one external environment.
python cli.py run "${COMMON_ARGS[@]}" --methods "scvi ldvae" --dims 20 --external-config external_tools.local.json --output results/selected/scvi_ldvae_20D

# CellVGAE through the corrected framework launcher.
python cli.py run "${COMMON_ARGS[@]}" --methods cellvgae --dims 2 --external-config external_tools.local.json --output results/selected/cellvgae_2D

# The manuscript's five-method multidimensional set.
python cli.py run "${COMMON_ARGS[@]}" --methods "pca umap scvi ldvae cellvgae" --dims 20 --external-config external_tools.local.json --output results/selected/unified_20D

# scGNN retains its native output width.
python cli.py run "${COMMON_ARGS[@]}" --methods scgnn --dims 128 --external-config external_tools.local.json --output "$PWD/results/selected/scgnn_128D"

# All ten methods at their method-specific dimensions.
python cli.py run "${COMMON_ARGS[@]}" --methods "pca tsne umap phate pacmap localpacmap scvi ldvae cellvgae scgnn" --external-config external_tools.local.json --output "$PWD/results/selected/method_specific"
```

For scVI alone, replace `"scvi ldvae"` with `scvi`; the same applies to any subset
within a supported task. `--dims "20 32 50"` requests all three dimensions for every
selected method. Restrict that comparison to the five multidimensional methods in
the manuscript. Do not combine scGNN with `--dims 2`, `20`, `32` or `50`.

Each direct CLI command creates dataset-prefixed embeddings, metrics, parameters and
method resource records in its output directory. A multi-method command combines its
selected methods in those files; it does not create a method subdirectory for each one.
The publication extractor expects separate method directories, so use the
[batch runner](#batch-benchmarking) for full multi-method figure reproduction.

To analyse your own data, replace the input path and label key with the actual file
and `adata.obs` column, and select the supported dimensions you need. Use
`--mode benchmark` for comparisons aligned with the paper. For flexible analysis,
`--mode tool` permits method-specific invocation settings: it passes a supplied
`--batch-key` to scVI/LDVAE and enables PHATE's internal `n_pca=100`. Input counts
and expression-layer requirements still apply in both modes.

## Batch benchmarking

`run_batch_scdrbench.sh` enumerates **only the top level** of `INPUT_DIR`, then starts a
separate `cli.py run` process for each dataset × dimension × method. It requires Linux
Bash, GNU time (`TIME_BIN`, normally `/usr/bin/time`), and an activated main environment.
`INPUT_DIR` and `OUTPUT_ROOT` are required in this release; previous personal server paths
were removed. Scientific defaults are unchanged: HVG 2000, seed 2025, sample 1000,
benchmark mode, compute mode auto; the retained fallback method is CellVGAE.

```bash
# Real-data 2D panel: set the input folder to your four prepared h5ad files.
INPUT_DIR=/absolute/path/to/real_h5ad OUTPUT_ROOT=results/real METHODS="pca tsne umap phate pacmap localpacmap scvi ldvae cellvgae" DIMS=2 DATA_TYPE=realdata PYTHON_BIN=python bash run_batch_scdrbench.sh

# Matched multidimensional panel, including sensitivity to output dimension.
INPUT_DIR=/absolute/path/to/real_h5ad OUTPUT_ROOT=results/real METHODS="pca umap scvi ldvae cellvgae" DIMS="20 32 50" DATA_TYPE=realdata PYTHON_BIN=python bash run_batch_scdrbench.sh

# Method-specific panel: empty DIMS means each method's default.
INPUT_DIR=/absolute/path/to/real_h5ad OUTPUT_ROOT=results/real METHODS="pca tsne umap phate pacmap localpacmap scvi ldvae cellvgae scgnn" DIMS="" DATA_TYPE=realdata PYTHON_BIN=python bash run_batch_scdrbench.sh
```

For simulations use a separate `OUTPUT_ROOT=results/simulated`, `DATA_TYPE=simulation`
and `LABEL_KEY=Group`. Do not pool real and simulated results when computing ranks.
For a custom label column supply `LABEL_KEY`; otherwise known filenames are resolved.

Other environment variables are `HVG`, `SEED`, `METRIC_SAMPLE`, `COMPUTE_MODE`, `MODE`,
`METRICS`, `TIME_BIN`, `RUN_ID` and `EXTRA_ARGS`. For example `EXTRA_ARGS="--no-save-h5ad"`
avoids completed h5ad files. Prefer `SCDRBENCH_EXTERNAL_CONFIG` for configuration paths
containing spaces; `EXTRA_ARGS` uses shell word splitting. `PYTHON_BIN` is quoted.
The script always passes `--create-counts-if-missing`; the strict raw-count audit remains active.

Outputs are `<OUTPUT_ROOT>/<2D|20D|32D|50D|method_default>/<dataset>/<method>/`.
The script normalizes filenames to `with_embeddings.h5ad`, `metrics.csv` and
`dimred_params.csv`. A nonempty run directory is refused to prevent accidental overwrite;
use a fresh root for reruns. Nonzero method processes are recorded and the batch exits
nonzero if any method fails. A successful exit still requires checking for metric NaNs/errors.

## Seed stability analysis

`run_seed_stability.py` varies model seeds while fixing evaluation sampling/KMeans
randomness. `configs/seed_stability.example.json` contains DE_0.1 (`de.prob_0.1.h5ad`),
Dropout_0.8 (`Dropout_0.8.h5ad`) and Zeisel (`ZeiselBrain_seurat.h5ad`). Their label keys
are Group, Group and level1class. The plan contains nine 2D methods, five 20D methods,
and scGNN at 128D: 15 configurations × 3 datasets × 5 seeds = 225 method runs.

Model seeds are 2021–2025; evaluation seed is 2025. The runner uses a fresh process per
run, sets `PYTHONHASHSEED`, forwards `--seed-external-methods`, records commands/configuration
and verifies expected metric values before treating a run as successful.

```bash
python run_seed_stability.py --config configs/seed_stability.example.json --input-dir /absolute/path/to/study_inputs --output-root results/seed_stability --external-config external_tools.local.json --dry-run
python run_seed_stability.py --config configs/seed_stability.example.json --input-dir /absolute/path/to/study_inputs --output-root results/seed_stability --external-config external_tools.local.json --resume
```

Both dry-run and execution require dataset files to exist. Filters `--only-methods` and
`--only-datasets` allow targeted runs. `--save-h5ad` is opt-in. `--summarize-only` rebuilds
summaries from runs matching the current source/configuration signatures; changed source
can invalidate historical signatures. Existing attempts are archived by the runner.

Outputs include `seed_stability_manifest.csv`, the resolved plan and six summary CSVs:
metrics_long, summary, status, metric_errors, failures and resources, each prefixed
`seed_stability_`. Summaries report mean, sample SD, median, minimum, maximum and range,
with expected/observed seed counts and completeness flags.

Setting a seed is not a proof of complete determinism. PaCMAP/LocalMAP use NumPy seeding;
scVI/LDVAE use their settings seed; CellVGAE's optional launcher seeds Python/NumPy/Torch;
scGNN receives its CLI seed. GPU kernels, graph search and implementation-specific RNGs
may remain nondeterministic. Ordinary main/OFAT CellVGAE runs do not explicitly receive
the model seed unless the external-seed switch is used; scGNN otherwise retains default seed 1.

## Hyperparameter sensitivity analysis

`run_hyperparameter_sensitivity.py` implements one-factor-at-a-time comparisons to a
reference setting. The supplied local plan is published as
`configs/hyperparameter_sensitivity.paper.json`: its scientific settings are unchanged,
while retaining the actual relative filenames/Group labels. The original `.example.json`
uses illustrative filenames/`cell_type` labels for some simulations; do not confuse it
with the paper mapping.

The five paper-plan datasets are DE_0.1, DE_0.01, Dropout_0.8, Cell_types_23 and Zeisel.
All runs use seed 2025, HVG 2000, metric sample 1000, benchmark mode and compute auto.

| Method / dimensions | Parameter | Tested levels | Reference |
|---|---|---|---|
| t-SNE / 2 | perplexity | 5, 30, 50 | 30 |
| UMAP / 2, 20 | n_neighbors | 5, 15, 50 | 15 |
| UMAP / 2, 20 | min_dist | 0.0, 0.1, 0.5 | 0.1 |
| PHATE / 2 | knn | 5, 36, 50 | 36 |
| PHATE / 2 | decay | 10, 15, 40 | 15 |
| PaCMAP / 2 | n_neighbors | 5, 10, 30 | 10 |
| PaCMAP / 2 | fp_ratio | 1.0, 2.0, 4.0 | 2.0 |
| LocalMAP / 2 | n_neighbors | 5, 10, 30 | 10 |
| LocalMAP / 2 | low_dist_thres | 5, 10, 20 | 10 |
| scVI / 20 | n_layers | 1, 2, 3 | 2 |
| scVI / 20 | dropout_rate | 0.0, 0.1, 0.3 | 0.1 |
| LDVAE / 20 | lr | 0.001, 0.005, 0.01 | 0.005 |
| LDVAE / 20 | max_epochs | 100, 250, 500 | 250 |
| CellVGAE / 20 | k | 5, 10, 30 | 10 |
| CellVGAE / 20 | epochs | 25, 50, 100 | 50 |
| scGNN / 128 | regu_epochs | 25, 50, 100 | 50 |

Reference settings are shared across the parameter sweeps of the same method/dimension:
there are 46 unique configurations per dataset, 230 total. PCA is not part of the OFAT plan.
Network dropout_rate and simulated data dropout are distinct concepts.

```bash
python run_hyperparameter_sensitivity.py --config configs/hyperparameter_sensitivity.paper.json --input-dir /absolute/path/to/study_inputs --output-root results/hp --external-config external_tools.local.json --dry-run
python run_hyperparameter_sensitivity.py --config configs/hyperparameter_sensitivity.paper.json --input-dir /absolute/path/to/study_inputs --output-root results/hp --external-config external_tools.local.json --resume
python scripts/summarize_hyperparameter_sensitivity.py --output-root results/hp
```

Each run stores `experiment_config.json`, `method_params.json`, `run_status.json`, `run.log`
and prefixed metrics/parameter files. Root files include `sensitivity_run_manifest.csv`
and `sensitivity_plan_resolved.json`. `summary/` contains `sensitivity_metrics_long.csv`,
parameter/metric/overall summaries, method resources, run status, failures and metric errors.
The manuscript parameter profiles use original metric differences: perturbed minus
reference for the five higher-is-better metrics, and reference minus perturbed for
EMD. Positive direction-adjusted changes indicate improvement. Curves show each metric
separately and the median at each parameter level across five datasets; Silhouette
scores are untransformed in these plots. Raw EMD itself remains lower-is-better.

The software additionally writes cross-metric sensitivity summaries using `analysis_*`
columns. Only in those columns, Silhouette score is mapped to `(s + 1)/2`, so its
analysis change is half the original change. The detailed table retains `value`,
`reference_value`, `raw_delta` and `oriented_delta` for the manuscript profiles.
These auxiliary summaries are separate from the paper's per-metric curves and
rank-based performance scores. Ordinary OFAT runs do not explicitly control CellVGAE's
model seed; repeat runs when separating parameter effects from random variation.
Resume checks include the CellVGAE execution hash.

## Metrics extraction

`extract_all_metrics.py` **merges metrics already computed by the benchmark**; it does
not rerun methods, compute new metrics, or generate manuscript rankings.

```bash
python extract_all_metrics.py --roots results/real results/simulated
```

For each root it scans numeric dimension folders (`2D`, `20D`, `32D`, `50D`, etc.) and
`method_default`, then dataset/method subfolders. It reads `metrics.csv` from batch runs,
or exactly one `*_metrics.csv` from a direct CLI run. No completed h5ad is required.
Ambiguous direct-run files or malformed/empty tables are reported; no loaded tables or
any processing error produces a nonzero extractor exit code.

The required source columns are `metric` and `value`; normal benchmark files also contain
`method` (the embedding key). The extractor renames that field to `embedding_key`, sets
`method` to the method-directory name and adds dataset, dimension mode, actual embedding
width and source path. Values are retained unchanged. Accidental `Unnamed:` index columns
are removed. Each method is concatenated across datasets within one comparison layer:

```text
results/real/Outcome_metrics/2D/pca_2D_metrics.csv
results/real/Outcome_metrics/20D/pca_20D_metrics.csv
results/real/Outcome_metrics/method_default/scgnn_method_default_metrics.csv
```

Use `Outcome_metrics/` itself as the plotting input root: its first directory component
identifies the comparison layer. Do not pass only `Outcome_metrics/2D` or an entire folder
mixing raw metrics with merged metrics. Use a clean result root when excluding obsolete methods;
extraction is not a cleanup tool for previously exported CSVs.

## Visualization and figure reproduction

`plot_scdrbench_nature_styles.py` reads the merged tables and computes the manuscript-style
within-dataset normalized ranks and hierarchical scores. It does not load raw expression.
The **current source registry** defines filenames and supported options; see
[the figure guide](docs/figures.md). The historical plotting transcript is retained
in the external maintainer archive rather than used as a current command reference.

```bash
python plot_scdrbench_nature_styles.py --list-figures
python plot_scdrbench_nature_styles.py --input-root results/real/Outcome_metrics --output-dir figures/real --analysis-type performance --data-type real --figures rank_2d rank_20d raw_2d raw_20d dimension tradeoff native --write-source-data
python plot_scdrbench_nature_styles.py --input-root results/simulated/Outcome_metrics --output-dir figures/simulated --analysis-type performance --data-type simulated --figures sim_heatmap_2d sim_heatmap_20d sim_heatmap_default
```

Figure families and exact source-derived stems/options are listed in
[docs/figures.md](docs/figures.md). They include rank heatmap/overall distributions,
raw metric panels, dimension sensitivity, structure–biology tradeoffs, method-specific
rankings, per-dataset bars, simulation-scenario heatmaps, runtime/memory comparisons,
seed distributions/rank consistency, OFAT response profiles and optional composites.
Standard exports are SVG with editable text, PDF and PNG (normally 400 dpi).
Composite mode requires **PyMuPDF**, which is not part of the original main requirements;
it assembles vector PDFs and exports companion formats using its own settings.

For paper seed stability figures (requires the complete supported study design):

```bash
python plot_scdrbench_nature_styles.py --analysis-type stability --seed-manifest-file results/seed_stability/seed_stability_manifest.csv --seed-summary-file results/seed_stability/summary/seed_stability_summary.csv --seed-metrics-file results/seed_stability/summary/seed_stability_metrics_long.csv --output-dir figures/stability --figures seed_distribution seed_rank_consistency
```

For OFAT profiles:

```bash
python plot_scdrbench_nature_styles.py --analysis-type hyperparameter --input-root results/hp/summary/sensitivity_metrics_long.csv --sensitivity-plan-json results/hp/sensitivity_plan_resolved.json --output-dir figures/hp --figures hp_profiles
```

For computational figures, use **nonoverlapping run-level resource tables**, not metric
tables or both combined and per-dataset copies of the same measurements. The method-stage
example is:

```bash
python plot_scdrbench_nature_styles.py --analysis-type compute --input-root results/real --resource-files results/real/batch_method_resource_usage_RUN_ID.tsv --output-dir figures/compute_real --data-type real --dimensions 2D 20D --figures compute_real --runtime-column method_elapsed_sec --runtime-unit seconds --memory-column method_peak_tree_rss_mb --memory-unit MiB
```

Replace `RUN_ID` with the actual timestamp/PID suffix. Multiple distinct dimension-run
logs can be supplied after `--resource-files`. For controlled cell-number simulations use
`--data-type simulated --figures runtime_scaling memory_scaling --cell-count-column n_cells`.
Supply simulation-control metadata when available; the script reports unverified controls
instead of inferring them. Selecting runtime and memory scaling together creates a combined
`simulated_computational_scalability` stem, as documented in the figure guide.

Plot selection `--skip-existing` skips existing exports; it does not validate scientific
provenance. `--bar-metrics`/`--bar-datasets` control dataset panels, and `--hp-filter-methods`,
`--hp-filter-parameters`, `--hp-filter-dimensions` restrict OFAT profiles. Generating a figure
does not prove that all expected methods, metrics and datasets were present: inspect coverage
messages and exported source tables. Repository figure IDs are not asserted to equal final
paper figure numbers; the author must confirm that mapping against the submitted manuscript.

## Evaluation metrics

Each comparison starts from shared cells and a common candidate gene set. Metric-specific
evaluation subsets are described below. Structural reference distances use the selected
log1p HVGs, standardized with all-cell
gene means/sample SDs (`ddof=1`), then materialized only for the evaluation subset.
The current code caps values **above +10 only** (`np.minimum`), not symmetric ±10 clipping.
The reference is standardized expression, not an independently known biological geometry.

| Metric | Interpretation and direction | Current main calculation |
|---|---|---|
| Trustworthiness | penalizes low-dimensional neighbors that were not close in the reference; higher is better | sklearn trustworthiness, Euclidean distance, k=30 |
| Continuity | assesses reference neighbors lost in the embedding; higher is better | same sklearn function with high/low inputs reversed, k=30 |
| Adjusted Rand index (ARI) | agreement between recovered groups and reference labels; higher is better | KMeans on all labeled embedding rows, known reference class count, n_init=20, evaluation seed |
| Silhouette score | separation/compactness of reference-labeled groups; higher is better | Euclidean silhouette on a label-stratified sample, default up to 1000 cells, min 2 per class when feasible |
| EMD | difference between high/low pairwise distance distributions; lower is better | each distance vector independently min–max normalized, then 1D Wasserstein (POT; SciPy fallback) |
| Pairwise distance Spearman correlation | preserves the ordering of distances between corresponding cell pairs; higher is better | Spearman correlation of Euclidean `pdist` vectors |

Trustworthiness, continuity, EMD and distance Spearman share the fixed uniform evaluation
sample (`obs['metric_sample_1000']`). Silhouette uses its own deterministic stratified
sample by default; **it is not necessarily the same subset**. ARI is not limited to 1000 cells.
Neighborhood metrics require more than 60 sampled cells because k=30 must be less than n/2.
Constant distance vectors return NaN for EMD; metric failures are recorded in the CSV.
The ordinary Spearman p-value is marked descriptive/non-inferential because cell-pair
distances are dependent. `distance_correlation` is a legacy name for distance Spearman,
not a statistical distance-correlation coefficient.

The publication plotting code ranks valid methods within each dataset/comparison layer;
EMD is ascending, the other five descending, ties use average ranks. The normalized score
is `1 - (rank - 1)/(N - 1)` (a lone valid method receives 1 but has no comparative meaning).
Global (Spearman/EMD) and local (trustworthiness/continuity) domains are averaged into
structure, ARI/silhouette into label-related biological utility, and structure/biology
receive equal total weight. Thus the four structural metrics each receive 12.5% and
ARI/silhouette each 25%. Overall scores are formed within datasets before cross-dataset
median aggregation. `cli.py summarize` is a separate legacy mean-rank summary and must
not be substituted for this publication scoring workflow.

## Reproducibility and resource measurements

For a paper reproduction, retain input file checksums and cell order, normalized layer
provenance, HVG masks, comparison-specific method lists, label keys, resolved study plans,
all model/evaluation seeds, external package/source versions and resource scopes.
Capture an environment after installation:

```bash
python scripts/capture_environment.py --external-config external_tools.local.json --output results/environment_capture
```

Use its documented options for the local environments; the captured repository snapshots
are evidence from one historical collection and are not a substitute for per-run logs.
Resource comparisons on a shared server can also vary with concurrent users and workloads.

`method_resource_usage.tsv` monitors the method adapter stage, including its internal input
exports, graph construction and training. Linux `/proc` sampling sums concurrent RSS for
the main process and live descendants every 0.2 s, including boundary reads; start, peak and
nonnegative peak-minus-start increment are recorded. This is host RAM, not GPU memory.
Shared pages can be counted more than once and short peaks can be missed. Fallback scopes
are recorded in `monitor_scope`; do not merge unlike scopes in one memory comparison.

The Bash GNU time records are **complete command** wall time and `%M` maximum RSS, including
input, common preprocessing and evaluation. GNU time maximum RSS is not the same statistic
as sampled concurrent process-tree RSS. Do not subtract them to estimate other stages.
The historical `_mb` fields actually use MiB (1024-based conversion); pass `--memory-unit MiB`
when plotting. Resource plots convert to decimal GB and label that conversion.

The release audit tested syntax, interfaces, all 15 test scripts, real small PCA/t-SNE
computations, six-metric extraction/plotting, ten toy seed runs, three toy OFAT runs and
resume behavior; exact evidence is in [repository_validation.md](repository_validation.md).
It did not repeat 19 × 4 dataset analyses or establish equality with manuscript numbers.
See [release information](docs/release_information.md) for data distribution and run provenance.

## Expected outputs

```text
results/
├── demo/
│   ├── 2D/Cells_160/pca/
│   │   ├── Cells_160_with_embeddings.h5ad   # direct CLI; optional with --no-save-h5ad
│   │   ├── Cells_160_metrics.csv            # raw long-form metrics and error fields
│   │   ├── Cells_160_dimred_params.csv      # actual parameters/environment metadata
│   │   └── method_resource_usage.tsv
│   └── Outcome_metrics/2D/pca_2D_metrics.csv
├── real/
│   ├── 2D/<dataset>/<method>/              # Bash names: metrics.csv, dimred_params.csv,
│   │   ├── with_embeddings.h5ad            # optional
│   │   ├── metrics.csv
│   │   ├── dimred_params.csv
│   │   ├── method_resource_usage.tsv
│   │   ├── run.log
│   │   └── external/<method>/<n>D/         # external methods only
│   ├── batch_resource_usage_<RUN_ID>.tsv
│   ├── batch_method_resource_usage_<RUN_ID>.tsv
│   ├── <dataset>_resource_usage_<RUN_ID>.tsv
│   └── <dataset>_method_resource_usage_<RUN_ID>.tsv
├── seed_stability/
│   ├── seed_stability_manifest.csv
│   ├── seed_stability_plan_resolved.json
│   ├── <dataset>/<task>/<method>/<n>D/seed_<seed>/
│   └── summary/seed_stability_*.csv
└── hp/
    ├── sensitivity_run_manifest.csv
    ├── sensitivity_plan_resolved.json
    ├── <dataset>/<method>/<n>D/<config_id>/
    └── summary/sensitivity_*.csv
```

Check for the requested embedding widths, correct number/order of cells, six finite metric
rows per method and no error strings, matching parameter records, successful resource/status
rows and complete seeds/configurations. An h5ad file or zero process exit code alone is insufficient.

## CellVGAE implementation and fixes

The installed CellVGAE 0.0.1b4 CLI is invoked through
`methods/_run_cellvgae_seeded.py`, which applies an in-memory Scanpy-KNN correction.
The installed package files are not overwritten. The verified upstream reference is
commit `9fe1e5f13bb2ceeaf7d7333862148082f3309725`.

| File / function | Original issue | Implementation | Validation |
|---|---|---|---|
| `_cellvgae_graph_fix.py::corrected_scanpy_graph` | upstream Scanpy branch uses distance values as integer destination IDs; optional cutoff uses indices | sparse row/column edge IDs and distance-value cutoff | 13 existing graph/CLI regressions, small sparse interface fixtures |
| `_run_cellvgae_seeded.py::main` | direct CLI execution would bypass in-memory correction | execute original CLI body in the imported module namespace; optional seed | synthetic external-package launcher tests |
| `cellvgae.py::run_cellvgae` | historical glob selection can pick stale output | bind loading to current runtime JSON; validate embedding dimensions | stale-file/interface regression |
| CellVGAE environment recipe | old upstream graph uses sparse `.A`; compatibility depends on SciPy | retain the SciPy 1.13.1 pin; current graph implementation avoids `.A` | before/after environment snapshots; no live training validation |

These are distinct bug fixes, compatibility measures and framework adaptations. Dense
counts export and 2D/20D/50D `latent_dim` selection are adaptations, not original algorithm bugs.
The model constructor, optimizer/training loop and embedding extraction remain in the upstream
CLI. Row count, finite values and width are checked, but positional `.npy` output does not
provide independent cell-ID-based order validation.

Runtime JSON records include correction ID/application flag, installed source/patch hashes,
package version, interpreter, seed/device and embedding hash. The default correction is
`scanpy_knn_edge_index_fix_v1`. Direct `python -m cellvgae` bypasses it. Use the corrected
launcher for the manuscript workflow. Source evidence, before/after diffs, code locations
and validation scope are documented in
[docs/CellVGAE_fixes.md](docs/CellVGAE_fixes.md).

## Troubleshooting

| Symptom | Check / action |
|---|---|
| `conda: command not found` | install Conda, initialise the Bash shell and open a new terminal; verify `conda --version` before environment creation |
| `invalid choice: doctor` | check that the terminal is in the current `scDRBench` source copy, rather than an older installation |
| `[WARN] external.config` about a missing local file | Main-only users can continue. For external methods, [generate the configuration once](#connect-the-installed-external-environments) from the repository root. |
| `No such file or directory` for a setup or test script | [Check the repository paths](#obtain-the-repository-and-check-the-platform). Check for an extra directory level after extracting or uploading files. |
| Configured Python cannot be found | regenerate `external_tools.local.json` on this workstation using the installed environment names |
| scGNN cannot import NumPy | Run step 2 of [Install scGNN](#install-scgnn) using the target interpreter. Then check pip, doctor and the 128D run. |
| Conda restore succeeds but `import scvi` fails | restore the corresponding pip inventory too; an explicit Conda file does not include pip-managed packages |
| CellVGAE `.A` attribute error | retain SciPy 1.13.1 in `cellvgae_env` and run the corrected-launcher check |
| CellVGAE `IndexFlatL2` / `nprobe` error | verify the adapter is using `KNN Scanpy`; use this release's adapter and corrected launcher rather than the Faiss path |
| Unused external methods reported as unconfigured | call `doctor --methods` with only the external methods selected for your analysis |
| `ModuleNotFoundError` | activate the main environment for orchestration; configure external interpreters separately; use `python -m pip` |
| HVG fallback or LOESS failure | install the recorded scikit-misc version; inspect count integrity, constant genes, sample size and input QC; do not silently switch the study recipe |
| Count audit rejects `.X` | provide original counts in `layers['counts']`; normalized/scaled expression cannot be relabeled as counts |
| Missing label column | use the actual `adata.obs` key or expected filename mapping; the strict audit rejects missing labels |
| NaN/absent metrics | inspect the CSV error column, label classes and sample size; k=30 needs >60 sampled cells |
| scGNN 2D/20D request | remove scGNN from matched lists; run 128D/method-default separately |
| LocalMAP unavailable | verify `pacmap.LocalMAP` exists in the intended environment; run doctor and compare the pinned recipe |
| CellVGAE import/build failure | match Torch and compiled PyG wheels before installing CellVGAE; see environment guide; supported package is 0.0.1b4 |
| CellVGAE CLI waits for input | upstream has an orientation-confirmation prompt for some cell/gene shapes; inspect its log/input orientation; no automatic answer is injected |
| CUDA unavailable | a CUDA build is not proof of accessible GPU; use CPU or verify drivers, device visibility and matching wheels in the external environment |
| No extracted metrics | check dimension/dataset/method layout and exact filenames; do not point the extractor at `Outcome_metrics` |
| Plot parser rejects IDs/metadata | use current `--help`/`--list-figures`; real/simulation bars and stability plots have explicit supported dataset-name rules |
| Duplicate resource rows | do not combine global resource logs with their per-dataset copies; select nonoverlapping files |
| Missing PyMuPDF in composite mode | install `pymupdf`; do not install the unrelated `fitz` package |
| Existing output directory | use a fresh root; direct CLI/OFAT scripts may overwrite files, whereas batch publication wrapper refuses nonempty runs |

## Data availability

The four real-data sources are:

| Benchmark name | Public record | Original study DOI | Reference label |
|---|---|---|---|
| BunisHSPC | [GSE158490](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE158490) | 10.1016/j.celrep.2020.108573 | labels |
| ZeiselBrain | [GSE60361](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60361) | 10.1126/science.aaa1934 | level1class |
| BacherTCell | [GSE162086](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162086) | 10.1016/j.immuni.2020.11.016 | new_cluster_names |
| ZilionisLung | [GSE127465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE127465), human subset | 10.1016/j.immuni.2019.03.009 | Major.cell.type |

The study used the Bioconductor [scRNAseq](https://bioconductor.org/packages/scRNAseq/)
collection. Cite both the data source and the original biological study as appropriate,
and cite the package when used for retrieval. The original retrieval, QC, annotation
filtering and raw-count H5AD export code is included under `reproducibility/original_R/`.
The portable entry point preserves its scientific expressions and adds output paths,
active export calls and environment/checksum records. See [paper data preparation](docs/data_preparation.md).
Each data-preparation run records its environment and exported-file checksums.
Public processed matrices do not imply unrestricted access to every original sequencing
record; follow each repository's human-data access and reuse conditions.

The original Splat generator defines all 19 conditions with a shared base seed of
123456; each condition is generated once. Its `dropout.mid` levels are logistic dropout
parameters, not measured zero fractions. The exact condition table is in the data guide.
`examples/make_example_data.py` remains a separately labeled toy fixture.

From the repository root (R dependencies and details in the guide):

```bash
Rscript scripts/prepare_paper_data.R simulate --output-dir data/simulated --dry-run
Rscript scripts/prepare_paper_data.R simulate --output-dir data/simulated
Rscript scripts/prepare_paper_data.R real --output-dir data/real
Rscript scripts/prepare_paper_data.R convert-sim --input-dir /absolute/path/to/splat_rds --output-dir data/converted_simulated
```

The `simulate` command runs the full original design, including 100,000 cells, and can
require substantial RAM and disk. Use `--dry-run` for a no-write plan check. Generated
`.h5ad` files contain raw counts in `.X`; pass `--label-key Group` for simulations and
the table's corresponding reference label for each real dataset. The R pipeline does
not perform Python HVG/log1p preprocessing; that remains in scDRBench.

This source release contains the data-preparation scripts rather than a precomputed
benchmark data/result archive. Use the public sources and commands above to generate
inputs for a new analysis.

## Citation and license

Identify the software used in your analysis by its repository URL and release tag or
commit hash. Cite the original method papers and public datasets used in the analysis.
See [citation guidance](docs/CITATION.md).

scDRBench-owned code is distributed under the [MIT license](LICENSE), as selected by the
maintainer for this release. Vendored scGNN retains its original
[MIT license](scGNN-master/LICENCE). The upstream CellVGAE reference snapshot retains
[its MIT notice](docs/licenses/CellVGAE-MIT.txt). Dependencies retain their own licenses:
notably the recorded PHATE 1.0.11 distribution declares GPLv2, PaCMAP lists Apache/MIT metadata,
and optional PyMuPDF has separate AGPL/commercial terms. They are installed separately;
the MIT file does not relicense dependencies, third-party data or combined binary/container
distributions. See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
