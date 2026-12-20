# Environment evidence and setup

## Scope

`requirements.txt` and `environments/main.yml` target Python 3.10. Historical
`environment-locks` snapshots were captured on 2026-08-04. They document package versions.
Per-run logs provide the environment and implementation provenance for individual outputs.

For publication, only private paths in the manifest and nonportable `pip @ file:///...`
build-path rows in freeze files were redacted. Scientific package pins were retained.
The original files and their checksums remain in the source audit inventory.

Run from the scDRBench root in Conda-enabled Bash on Linux x86-64. Install
the main environment first. Choose only the external families you need. Main
covers PCA, t-SNE, UMAP, PHATE, PaCMAP and LocalMAP. DCA has no adapter in
this release. The bundled scGNN source is required only for scGNN.
If scGNN is already missing NumPy, go to [step 2](#install-scgnn).

## Installation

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
An absent external config can produce a warning for main-only use. No external
methods are needed for the PCA smoke test.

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
[the correction notes](CellVGAE_fixes.md). Keep the CPU and CUDA builds separate.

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

Activate the main environment and run **one** profile. Configuration writes a complete
local JSON file. A narrower profile replaces previous entries. Back up custom local
settings first. Use the actual environment names on your machine. Empty names disable
unused families. LDVAE and scVI share an interpreter. Use absolute paths for scGNN,
including input and output, because its child process runs inside the source directory.

```bash
conda activate scDRBench_env
export SCDRBENCH_ROOT="$PWD"
export SCGNN_ROOT="$PWD/scGNN-master"
```

**Only scGNN**

```bash
python scripts/configure_external_tools.py --scvi-env "" --cellvgae-env "" --scgnn-env scgnn_env --scgnn-dir "$SCGNN_ROOT"
python cli.py doctor --methods scgnn --external-config external_tools.local.json --strict
python tests/smoke_methods.py --methods scgnn --external-config external_tools.local.json
```

**Only scVI and LDVAE**

```bash
python scripts/configure_external_tools.py --scvi-env scvi_env --cellvgae-env "" --scgnn-env ""
python cli.py doctor --methods "scvi ldvae" --external-config external_tools.local.json --strict
python tests/smoke_methods.py --methods scvi ldvae --external-config external_tools.local.json
```

**Only CellVGAE**

```bash
python scripts/configure_external_tools.py --scvi-env "" --cellvgae-env cellvgae_env --scgnn-env ""
python cli.py doctor --methods cellvgae --external-config external_tools.local.json --strict
python tests/smoke_methods.py --methods cellvgae --external-config external_tools.local.json
```

**All four environments**

```bash
python scripts/configure_external_tools.py --scvi-env scvi_env --cellvgae-env cellvgae_env --scgnn-env scgnn_env --scgnn-dir "$SCGNN_ROOT"
cat external_tools.local.json
python cli.py doctor --methods "scvi ldvae cellvgae scgnn" --external-config external_tools.local.json --strict
python tests/smoke_methods.py --methods pca tsne umap phate pacmap localpacmap scvi ldvae cellvgae scgnn --external-config external_tools.local.json
```

For a subset, replace each unused environment name with `""`, then include only
the installed external methods in the quoted doctor list. The smoke test takes
separate names. To check just the six main methods, run
`python tests/smoke_methods.py --methods pca tsne umap phate pacmap localpacmap`.

The test runs real CPU embeddings with 160 synthetic cells, 100 HVGs and a
100-cell evaluation sample. It checks the dimensions (2, 20 or 128), six finite
metrics, parameters, successful resource logging and the CellVGAE graph correction
when applicable. Each invocation creates a new directory under `results/`.
Doctor checks imports and interfaces without training. A successful doctor check
alone cannot establish numerical reproducibility.

## Legacy scGNN installation notes

- A restored Conda base has Python 3.6.8, pip 21.2.2, setuptools 58.0.4 and
  wheel 0.37.1. A plain `pip` from the main shell can install into the wrong
  environment. Check `conda run -n scgnn_env python -m pip --version`.
- [PyPI Torch 1.10.2](https://pypi.org/project/torch/1.10.2/#files) has a CPython
  3.6 manylinux1 x86-64 wheel. The unqualified pinned version does not prove the
  original build or device. The adapter's generated config hides CUDA by default.
  [python-igraph 0.8.3](https://pypi.org/project/python-igraph/0.8.3/#files)
  has a CPython 3.6 manylinux2010 x86-64 wheel. The import name is `igraph`.
  [UMAP 0.3.10](https://pypi.org/project/umap-learn/0.3.10/#files) needs
  source archive access. Verify your mirror carries these files.
- If the original Conda URLs disappear, try the following alternative base
  in a **new** environment name and use that name throughout. This fallback
  depends on retained Anaconda defaults packages and channel access.

```bash
conda create -n scgnn_alt --override-channels -c defaults python=3.6.8 pip=21.2.2 setuptools=58.0.4 wheel=0.37.1 -y
conda run -n scgnn_alt python -m pip install --index-url https://pypi.org/simple -r requirements-scgnn.txt
conda run -n scgnn_alt python -m pip check
```

For a deliberately CPU-only build, use this **instead of** step 2's install
command on a clean base. The official local version suffix changes the binary.
The same import, doctor and training checks apply. Keep the build choice in
the run provenance.

```bash
conda run -n scgnn_env python -m pip install --index-url https://pypi.org/simple -f https://download.pytorch.org/whl/cpu/torch/ "torch==1.10.2+cpu" -r requirements-scgnn.txt
```

If pip cannot reach the old files, build a wheelhouse on a compatible connected
Linux machine using the same Python 3.6.8 base. Transfer the new directory
and checksum file together. Keep the original freeze unchanged.

```bash
# Connected host, use a new directory
mkdir scgnn-wheels
conda run -n scgnn_env python -m pip wheel -r requirements-scgnn.txt -w scgnn-wheels
sha256sum scgnn-wheels/*.whl > scgnn-wheels.sha256
# Target host, after restoring the Conda base
sha256sum -c scgnn-wheels.sha256
conda run -n scgnn_env python -m pip install --no-index --find-links "$PWD/scgnn-wheels" -r requirements-scgnn.txt
conda run -n scgnn_env python -m pip check
```

## Devices and records

The [migration guide](../README.md#moving-to-a-new-linux-workstation) provides the
four two-stage restoration recipes. Restore the corresponding pip inventory for
each Conda base. Do not run the old pre-fix CellVGAE inventory or reuse a different
workstation's JSON. If using non-Conda interpreters, copy
`external_tools.example.json` to `external_tools.local.json` and supply absolute
executable paths and the directory containing `scGNN.py`.

Direct CLI runs default to CPU. The batch and study plans use auto. Record the
actual device and wheel build. The shipped scVI stack contains CUDA 13 packages
without an original Torch index. Its CPU recipe is a separate deployment.
See the [official PyTorch build indexes](https://download.pytorch.org/whl/)
and [PyG installation guide](https://pytorch-geometric.readthedocs.io/en/latest/install/installation.html).
A CUDA route requires compatible drivers and matching Torch/PyG binaries.
The CPU CellVGAE requirements cannot be used for CUDA.

```bash
# From scDRBench_env after verification
python scripts/capture_environment.py --external-config external_tools.local.json
```

For main only, omit the config option. Captures default to new UTC-labelled
directories under `results/`. Inspect the manifest for package export return
codes and any absent Conda records. Archive the source revision or file hashes,
the exact wheel indexes, hardware allocation and device logs separately.
The bundled scGNN source has no recoverable upstream commit ID.

## Verification scope

- The distributed inventories were checked against release metadata and Linux
  wheel tags. The 43 distinct Conda explicit package URLs responded to HTTP HEAD
  at audit time. Future availability and content are not guaranteed.
- Linux x86-64, glibc 2.34, CPython 3.10.20 dependency resolution was checked
  with uv for the main pins, scVI CPU, the scVI CUDA inventory and CellVGAE CPU.
  This did not create Linux environments or run CUDA.
- For Linux CPython 3.6.8, pip resolved all 30 scGNN pins for both Torch choices.
  The CPU wheels were downloaded and the pure Python UMAP wheel was built on
  the test host. pip 21.2.2 running under Python 3.10 also resolved the local
  CPU wheels offline for the Linux 3.6.8 target. The historical PyPI Torch
  build was checked by metadata.
  Neither the legacy interpreter nor scGNN training ran on this Windows host.
- On Windows x86-64, three isolated Python 3.10.20 CPU environments passed
  pip check and strict doctor for the main stack, scVI, LDVAE and CellVGAE.
  Actual CLI runs passed for the six main methods at 2D and those three external
  methods at 20D. The fixture used 160 synthetic cells, 300 genes, 100 HVGs and
  100 evaluation cells. The test used a conda-forge Annoy 1.17.3 binary,
  pip for the main stack and uv for the external stacks. These were independent
  test environments, not full Linux Conda restores. On Windows use
  `$env:PYTHONUTF8="1"` in PowerShell before starting Python to avoid log
  decoding failures. The scGNN source imports Unix-specific modules.
