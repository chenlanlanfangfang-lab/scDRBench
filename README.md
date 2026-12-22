# scDRBench

## Introduction

scDRBench helps you run and compare 10 methods for reducing the dimensions of
single-cell RNA sequencing data. Start with an AnnData file (`.h5ad`). You can
make a 2D map of cells, save more dimensions for later analysis, and compare
six scores, running time and memory use.

**New here?** [Install the main environment](#installation) and
[try PCA on 160 cells](#quick-start). You can do both without your own data.

**Already installed?** [Check your data](#prepare-your-own-data) or
[run a method](#run-dimensionality-reduction).

### Contents

| Getting started | Working with data | Further reading |
|---|---|---|
| [1. Introduction](#introduction) | [5. Prepare your data](#prepare-your-own-data) | [9. Results and figures](#collect-results-and-create-figures) |
| [2. Supported methods](#supported-methods) | [6. Run methods](#run-dimensionality-reduction) | [10. Reproduce the study](#reproduce-the-study) |
| [3. Installation](#installation) | [7. Understand the results](#understand-the-results) | [11. Troubleshooting](#troubleshooting) |
| [4. Quick start](#quick-start) | [8. Additional analyses](#run-additional-analyses) | [12. Citation and license](#citation-and-license) |

## Supported methods

Everyone needs the main environment (`scDRBench_env`). The last column lists
any extra environment you need. The default applies when you leave out `--dims`.

| Method | Name for `--methods` | Default dimensions | Extra environment |
|---|---|---:|---|
| PCA | `pca` | 50 | None |
| t-SNE | `tsne` | 2 | None |
| UMAP | `umap` | 2 | None |
| PHATE | `phate` | 2 | None |
| PaCMAP | `pacmap` | 2 | None |
| LocalMAP | `localpacmap` | 2 | None |
| scVI | `scvi` | 10 | `scvi_env` |
| LDVAE | `ldvae` | 10 | `scvi_env` |
| CellVGAE | `cellvgae` | 50 | `cellvgae_env` |
| scGNN | `scgnn` | 128 | `scgnn_env` |

PCA uses fewer dimensions if there are too few cells or selected genes.
In scDRBench, scGNN supports only 128 dimensions.

<a id="installation-and-dependencies"></a>
<a id="moving-to-a-new-linux-workstation"></a>

## Installation

These commands use **Linux x86-64**, Bash, Git and Conda
([Miniforge](https://github.com/conda-forge/miniforge) or
[Miniconda](https://www.anaconda.com/docs/getting-started/miniconda/install#linux)).
Use a terminal where `conda --version` works.

### 3.1 Download scDRBench

```bash
git clone https://github.com/chenlanlanfangfang-lab/scDRBench.git
cd scDRBench
```

If you downloaded a ZIP, extract it and open the folder containing `cli.py`.
Run all commands from that folder.

### 3.2 Install the main environment

This step installs the first six methods in the table. You need a C++ compiler
for Annoy. If your server has no compiler, see [Troubleshooting](#troubleshooting)
before the pip step.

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

Look for `0 failed` and a final `PASS` from the PCA test. The message
`[WARN] external.config` is expected before you set up extra methods.

**Only using the first six methods?** Go straight to [Quick start](#quick-start).

### 3.3 Install additional environments

Open the sections you need. For all ten methods, install all three.
Keep `scDRBench_env` active. Each `conda run -n` command uses the environment
named after `-n`.

The scVI and CellVGAE commands use CPU packages. Use Linux with glibc 2.28
or later for these builds. See [environment details](docs/environments.md)
for package versions and GPU notes.

<details>
<summary>scVI and LDVAE share one environment</summary>

```bash
conda create -n scvi_env -c conda-forge python=3.10.20 pip -y
conda run -n scvi_env python -m pip install \
  -f https://download.pytorch.org/whl/cpu/torch/ \
  "torch==2.13.0+cpu" -r requirements-scvi.txt
conda run -n scvi_env python -m pip check
conda run -n scvi_env python -c 'import torch, scvi, anndata; from scvi.model import SCVI, LinearSCVI; print(scvi.__version__, torch.__version__)'
```

</details>

<details>
<summary>CellVGAE</summary>

```bash
conda create -n cellvgae_env -c conda-forge python=3.10.20 pip -y
conda run -n cellvgae_env python -m pip install -r requirements-cellvgae.txt
conda run -n cellvgae_env python -m pip check
conda run -n cellvgae_env python -c 'import torch, torch_scatter, torch_sparse, torch_geometric, faiss, cellvgae; print(torch.__version__)'
conda run -n cellvgae_env python methods/_run_cellvgae_seeded.py --check
```

Use `python cli.py run` to apply the [CellVGAE graph fix](docs/CellVGAE_fixes.md)
automatically. Running `python -m cellvgae` directly skips the fix.

</details>

<details>
<summary>scGNN requires both Conda and pip</summary>

**Step 1. Create the Python 3.6.8 environment.**

```bash
conda create -n scgnn_env --file environment-locks/scgnn-conda-explicit.txt -y
conda run -n scgnn_env python -c 'import sys; print(sys.version); assert sys.version_info[:3] == (3, 6, 8)'
```

**Step 2. Install NumPy, SciPy, PyTorch and the other packages.**
If you already completed step 1 and NumPy is missing, start here.

```bash
conda run -n scgnn_env python -m pip install \
  --index-url https://pypi.org/simple -r requirements-scgnn.txt
conda run -n scgnn_env python -m pip check
conda run -n scgnn_env python -c 'import numpy, scipy, pandas, sklearn, networkx, torch, igraph, umap, numba, munkres, seaborn, tqdm; print(numpy.__version__, scipy.__version__, torch.__version__)'
conda run -n scgnn_env python "$PWD/scGNN-master/scGNN.py" --help
```

Keep the pip version that comes with this environment. Use the
`requirements-scgnn.txt` in the project folder. The file inside `scGNN-master/`
lists different versions. The generated configuration runs scGNN on CPU.

</details>

### 3.4 Configure external environments

**Choose one option.** Run it once from `scDRBench_env` after installing
all the extra environments you want. The script saves their paths in
`external_tools.local.json`. Each successful run replaces the whole file.

**All three extra environments** with the names above and the bundled `scGNN-master/` folder

```bash
python scripts/configure_external_tools.py
```

**Only some extra environments** — expand one option below. Each option includes its own checks.
An empty name (`""`) tells the script to skip an environment.

<details>
<summary>scVI and LDVAE</summary>

```bash
python scripts/configure_external_tools.py --cellvgae-env "" --scgnn-env "" &&
python cli.py doctor --methods "scvi ldvae" --external-config external_tools.local.json --strict &&
python tests/smoke_methods.py --methods scvi ldvae --external-config external_tools.local.json
```

</details>

<details>
<summary>CellVGAE</summary>

```bash
python scripts/configure_external_tools.py --scvi-env "" --scgnn-env "" &&
python cli.py doctor --methods "cellvgae" --external-config external_tools.local.json --strict &&
python tests/smoke_methods.py --methods cellvgae --external-config external_tools.local.json
```

</details>

<details>
<summary>scGNN</summary>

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

If you chose other names, add the matching option to the configuration command,
for example `--scvi-env my_scvi`. Use `conda env list` to check the names.
For a different scGNN folder, add `--scgnn-dir /full/path/to/scGNN-master`.

Look for `Wrote:` followed by the file path. Keep the file on this computer.
Reuse it for new datasets and new terminal sessions. Regenerate it only when
the paths or the set of installed environments change.

### 3.5 Check the installation

`doctor` checks packages and paths. The second command runs each method on
160 example cells and checks the output dimensions, all six scores and the run records.

**For all ten methods**, run these two commands. If you used a partial setup
above, you already ran the checks for those methods.

```bash
python cli.py doctor --methods "scvi ldvae cellvgae scgnn" \
  --external-config external_tools.local.json --strict &&
python tests/smoke_methods.py \
  --methods pca tsne umap phate pacmap localpacmap scvi ldvae cellvgae scgnn \
  --external-config external_tools.local.json
```

Look for `0 warnings, 0 failed` and one `PASS` per tested method.
With `--strict`, a warning or failure stops the second command from running.
The test saves its files in a new folder under `results/`.

## Quick start

Use the main environment for every method. If you open a new terminal, return
to the folder containing `cli.py` and run `conda activate scDRBench_env`.

**1. Create a small example with 160 cells and 300 genes.**

```bash
python examples/make_example_data.py --output data/example/Cells_160.h5ad
```

**2. Run PCA in two dimensions and calculate all six scores.**

```bash
python cli.py run \
  --input data/example/Cells_160.h5ad \
  --output results/demo/2D/Cells_160/pca \
  --methods pca --dims 2 \
  --data-type simulation --label-key Group \
  --hvg 100 --evaluation-seed 2025 \
  --metrics "pairwise_distance_spearman EMD ARI silhouette trustworthiness_continuity"
```

`Group` is the column that contains the cell labels. We select 100 genes
because this example is small. The last metric option calculates two scores.
Use a fresh output folder to keep earlier results.

**3. View the scores.**

```bash
python - <<'PY'
import pandas as pd

scores = pd.read_csv("results/demo/2D/Cells_160/pca/Cells_160_metrics.csv")
print(scores[["metric", "value"]].to_string(index=False))
PY
```

You should see six rows with numeric values. To see the cells on a map,
go to [Create figures](#92-create-figures).

## Prepare your own data

Use an AnnData file (`.h5ad`) with one row per cell and one column per gene.
Filter low-quality cells and genes before running scDRBench.
The program checks your input and selects genes for you.

| What to check | What scDRBench needs |
|---|---|
| Cell and gene names | Unique names for the cells and for the genes |
| Expression matrix (`.X`) | No missing or infinite values |
| Raw counts | Nonnegative whole numbers in `adata.layers["counts"]` or raw counts in `.X` |
| Cell types | A column in `adata.obs` with a label for each cell to calculate ARI and Silhouette |
| Batch information | Optional column in `adata.obs`, such as `sample_id` |

Replace `data/my_cells.h5ad` with your file path. Run this in the terminal
to find the available layers and label columns.

```bash
python - <<'PY'
import anndata as ad

adata = ad.read_h5ad("data/my_cells.h5ad", backed="r")
print("Cells and genes:", adata.shape)
print("Layers:", list(adata.layers))
print("Cell information:", list(adata.obs.columns))
print("Unique names:", adata.obs_names.is_unique, adata.var_names.is_unique)
adata.file.close()
PY
```

- If `counts` is missing and `.X` contains raw counts, add `--create-counts-if-missing`.
  If `.X` was normalized or log-transformed, get the raw counts from the original data.
- If `adata.obs` contains `cell_type`, use `--label-key cell_type`.
  Without labels, request the four structure scores with
  `--metrics "pairwise_distance_spearman EMD trustworthiness_continuity"`.
- By default, scDRBench selects up to 2,000 highly variable genes (HVGs).
  It uses raw counts for scVI, LDVAE and CellVGAE. Other methods receive
  normalized, log-transformed values for the selected genes.
- When creating `log1p`, scDRBench scales each cell to 10,000 total counts
  before applying `log1p`. If your file already has a `log1p` layer, check
  how it was prepared. The program reuses it.

## Run dimensionality reduction

### 6.1 Run a single method

Here is a UMAP example for real data. Change the input path, output folder
and label column to match your data. This example assumes a `counts` layer.

```bash
python cli.py run \
  --input data/my_cells.h5ad --output results/my_umap \
  --methods umap --dims 2 \
  --data-type realdata --label-key cell_type \
  --seed 2025 --evaluation-seed 2025 \
  --metrics "pairwise_distance_spearman EMD ARI silhouette trustworthiness_continuity"
```

### 6.2 Run multiple methods

Put the method names in one pair of quotes. Try this with the
[quick start](#quick-start) data.

```bash
python cli.py run \
  --input data/example/Cells_160.h5ad --output results/combined \
  --methods "pca tsne umap" --dims 2 \
  --data-type simulation --label-key Group \
  --hvg 100 --evaluation-seed 2025 \
  --metrics "pairwise_distance_spearman EMD ARI silhouette trustworthiness_continuity"
```

This saves all three results in one file. To prepare separate folders for
comparison plots, use [batch analysis](#81-batch-analysis).

### 6.3 Choose output dimensions

| Your goal | Option |
|---|---|
| Draw a cell map | `--dims 2` |
| Save 20 coordinates per cell | `--dims 20` |
| Compare several dimensions | `--dims "20 32 50"` |
| Use each method's default | Leave out `--dims` |

Each requested dimension applies to every selected method. Run scGNN separately
with `--dims 128` or use method defaults. Use absolute paths for scGNN because
it runs from its own folder.

```bash
python cli.py run \
  --input "$PWD/data/my_cells.h5ad" --output "$PWD/results/my_scgnn" \
  --methods scgnn --dims 128 --data-type realdata --label-key cell_type \
  --external-config external_tools.local.json \
  --metrics "pairwise_distance_spearman EMD ARI silhouette trustworthiness_continuity"
```

### 6.4 Choose a running mode

| Option | When to use it |
|---|---|
| `--mode benchmark` (default) | Compare methods using the same cells and candidate genes. PHATE skips PCA. scVI and LDVAE train without a batch variable. |
| `--mode tool` | Use PHATE with `n_pca=100`, or pass a batch column to scVI and LDVAE during training. |

Both modes can use `--batch-key` when selecting genes.

<details>
<summary>Common options for python cli.py run</summary>

| Option | Meaning |
|---|---|
| `--input`, `--output` | Input file and folder for new results |
| `--methods` | Pick methods explicitly. The default list includes scVI and LDVAE. |
| `--dims` | Number of coordinates per cell |
| `--data-type` | `realdata` or `simulation`. Set this for later plots. |
| `--label-key`, `--batch-key` | Cell type and batch columns |
| `--hvg` | Number of genes to select (default 2,000) |
| `--seed` | Model seed (default 2025) |
| `--evaluation-seed` | Seed for sampling and K-means. If omitted, it follows `--seed`. |
| `--metric-sample` | Maximum cells sampled for evaluation (default 1,000). ARI uses all labeled cells. |
| `--metrics` | Default scores are distance Spearman, EMD, ARI and Silhouette. Add `trustworthiness_continuity` for both neighborhood scores. |
| `--compute-mode` | `cpu` by default. `auto` lets each method use available hardware. |
| `--external-config` | Path to the local JSON file for additional methods |
| `--no-save-h5ad` | Save tables only. Keep the H5AD file if you want to plot cells or repeat evaluation. |

Run `python cli.py run --help` for all options.

</details>

## Understand the results

### 7.1 Output files

At the end of a run, scDRBench prints the paths to your files.
For the quick start, open `results/demo/2D/Cells_160/pca/`.

| File | What you will find |
|---|---|
| `Cells_160_with_embeddings.h5ad` | Cell data and the coordinates saved by each method |
| `Cells_160_metrics.csv` | One row per method, dimension and score |
| `Cells_160_dimred_params.csv` | Settings and software details for each method |
| `method_resource_usage.tsv` | Time and memory used during each method |

To read the coordinates in Python, open the saved file and check `obsm`.
Each row contains the coordinates of one cell.

```python
import anndata as ad

adata = ad.read_h5ad("results/demo/2D/Cells_160/pca/Cells_160_with_embeddings.h5ad")
print(list(adata.obsm))
print(adata.obsm["X_pca_2D"].shape)  # (160, 2)
```

### 7.2 Evaluation metrics

| Score | What it measures | Better |
|---|---|---|
| Distance Spearman | How well cell pairs keep their order from nearest to farthest | Higher |
| Earth mover's distance (EMD) | Difference between the two distributions of scaled cell distances | Lower |
| Trustworthiness | How often nearby cells in the new map were also close in the original data, accounting for their ranks | Higher |
| Continuity | How well the map keeps the original neighbors of each cell, accounting for their ranks | Higher |
| Adjusted Rand index (ARI) | Agreement between K-means clusters and the cell labels | Higher |
| Silhouette | How well cells group with their own label and separate from other labels | Higher |

The first four scores use the same random sample of up to 1,000 cells.
The reference is standardized gene expression. The two neighborhood scores
use 30 neighbors and require at least 61 sampled cells.
Silhouette samples up to 1,000 cells separately by cell type.
ARI uses all labeled cells and sets the number of clusters to the number of
cell types. Sampling for evaluation leaves the fitted coordinates unchanged.

## Run additional analyses

Each analysis below is optional. Use separate output folders for different
experiments. The small examples in 8.2 and 8.3 use the [quick start](#quick-start)
data and need only the main environment.

### 8.1 Batch analysis

Use this when you have several files or want a separate folder per method.
The script reads files directly inside `INPUT_DIR`. It needs GNU time
(usually `/usr/bin/time`). Put your real data in `data/real/` and change
`cell_type` to your label column.

```bash
INPUT_DIR="$PWD/data/real" OUTPUT_ROOT="$PWD/results/real" \
  METHODS="pca tsne umap" DIMS=2 \
  DATA_TYPE=realdata LABEL_KEY=cell_type PYTHON_BIN=python \
  bash run_batch_scdrbench.sh
```

For simulated data, use `DATA_TYPE=simulation`, the matching label column
(e.g. `LABEL_KEY=Group`), and a separate output folder.
Set `DIMS=""` for method defaults. This script uses `auto` for the device.

Look in `results/real/2D/<dataset>/<method>/` for `metrics.csv`,
`dimred_params.csv`, `with_embeddings.h5ad`, `method_resource_usage.tsv`
and `run.log`. Choose a fresh output folder to repeat a batch.

### 8.2 Model seed stability

This example runs PCA and t-SNE with five model seeds each.
The cell sampling and K-means seed stay at 2025.

```bash
python run_seed_stability.py \
  --config examples/seed_stability.toy.json \
  --input-dir data/example --output-root results/toy_seeds --resume
```

Open `results/toy_seeds/summary/seed_stability_summary.csv` to compare
the scores across seeds. For individual runs, use `seed_stability_metrics_long.csv`
in the same folder.

### 8.3 Hyperparameter sensitivity

This example changes one t-SNE setting, perplexity, to 5, 30 and 50.
The reference value is 30.

```bash
python run_hyperparameter_sensitivity.py \
  --config examples/hyperparameter_sensitivity.toy.json \
  --input-dir data/example --output-root results/toy_hp --resume
```

Open `results/toy_hp/summary/sensitivity_parameter_summary.csv` for a summary.
Use `sensitivity_metrics_long.csv` in the same folder to see each change.
In `oriented_delta`, positive values mean improvement, including for EMD.

Both scripts accept `--dry-run` to check a plan before running it.
Use `--resume` to skip completed runs that still match the plan.

### 8.4 Evaluation sampling stability

Use saved coordinates to check whether sampling different cells changes the
scores. This step does not train the models again. Keep the H5AD files and
metric tables from a batch. Use datasets with more than 1,000 cells to see
the effect of changing the sample.

```bash
python run_evaluation_sampling_sensitivity.py \
  --real-root results/real --output-root results/sampling \
  --dimensions 2D 20D --sizes 1000 \
  --seeds 2021 2022 2023 2024 2025 --ari-seed 2025 --dry-run
```

Remove `--dry-run` to calculate the scores. Add `--sim-root results/simulated`
to include simulations. Keep the output folder outside both input folders.
Check `baseline_check.csv` and `embedding_audit.csv` before using
`sampling_seed_summary.csv`. The reference uses up to 1,000 cells and seed 2025.

## Collect results and create figures

### 9.1 Collect results

For the quick start, merge the scores you already calculated.

```bash
python extract_all_metrics.py --roots results/demo
```

The merged file is `results/demo/Outcome_metrics/2D/pca_2D_metrics.csv`.
For a real batch, replace `results/demo` with `results/real`.
The script expects `<dimension>/<dataset>/<method>/` under each root.
The combined file from section 6.2 is for viewing the methods together.

### 9.2 Create figures

**Plot cells** using the saved coordinates. You can skip the merge step for this plot.

```bash
python cli.py plot \
  --h5ad results/demo/2D/Cells_160/pca/Cells_160_with_embeddings.h5ad \
  --label-key Group --output figures/cells
```

Open `figures/cells/embedding_grid.png`.

**Plot the six scores** using the merged table from section 9.1.

```bash
python plot_scdrbench_nature_styles.py \
  --input-root results/demo/Outcome_metrics --output-dir figures/demo \
  --analysis-type performance --data-type simulated \
  --figures raw_2d --write-source-data
```

Open `figures/demo/candidate_2_2D_raw_metric_panels.png`.
The example only runs PCA, so the plot script reports the other methods as missing.

| Data | `cli.py run --data-type` | Plot script `--data-type` |
|---|---|---|
| Real | `realdata` | `real` |
| Simulated | `simulation` | `simulated` |

Run `python plot_scdrbench_nature_styles.py --list-figures` for available plots.
See the [figure guide](docs/figures.md) for more examples.

<details>
<summary>Plot the full study results</summary>

The seed and hyperparameter plots expect the datasets in the study plans.
Use the small example tables directly for sections 8.2 and 8.3.

```bash
python plot_scdrbench_nature_styles.py \
  --analysis-type performance --data-type real \
  --input-root results/real/Outcome_metrics --output-dir figures/real \
  --figures rank_2d rank_20d raw_2d raw_20d dimension tradeoff native

python plot_scdrbench_nature_styles.py \
  --analysis-type stability --output-dir figures/stability \
  --seed-manifest-file results/seed_stability/seed_stability_manifest.csv \
  --seed-summary-file results/seed_stability/summary/seed_stability_summary.csv \
  --seed-metrics-file results/seed_stability/summary/seed_stability_metrics_long.csv \
  --figures seed_distribution seed_rank_consistency

python plot_scdrbench_nature_styles.py \
  --analysis-type hyperparameter --output-dir figures/hp \
  --input-root results/hp/summary/sensitivity_metrics_long.csv \
  --sensitivity-plan-json results/hp/sensitivity_plan_resolved.json \
  --figures hp_summary
```

For the sampling seed plot, include both real and simulated results in section 8.4.

```bash
python plot_scdrbench_nature_styles.py \
  --analysis-type evaluation-sampling --input-root results/sampling \
  --output-dir figures/sampling --figures evaluation_seed
```

If you have separate simulation runs for different data generation seeds,
place each set of merged tables under `results/replicates/<seed>/Outcome_metrics/`.

```bash
python plot_scdrbench_nature_styles.py \
  --analysis-type simulation-seed --input-root results/replicates \
  --output-dir figures/replicates --figures sim_seed_rank_heatmap
```

</details>

## Reproduce the study

### Data availability

The repository includes scripts for preparing data. Download or generate
the input files before running the study. The quick start uses separate example data.

The study uses 19 Splat simulation settings (seed 123456) and four real
datasets from Bioconductor's [scRNAseq](https://bioconductor.org/packages/scRNAseq/)
package. Follow the access and reuse terms of each data source.

| Dataset | Public record | Original study DOI | Label column |
|---|---|---|---|
| BunisHSPC | [GSE158490](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE158490) | 10.1016/j.celrep.2020.108573 | `labels` |
| ZeiselBrain | [GSE60361](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60361) | 10.1126/science.aaa1934 | `level1class` |
| BacherTCell | [GSE162086](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162086) | 10.1016/j.immuni.2020.11.016 | `new_cluster_names` |
| ZilionisLung | [GSE127465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE127465) (human cells) | 10.1016/j.immuni.2019.03.009 | `Major.cell.type` |

Install the R packages in the [data preparation guide](docs/data_preparation.md).
Preview the two plans first. Remove `--dry-run` to create the files.
The largest simulation has 100,000 cells and may need substantial memory and disk space.

```bash
Rscript scripts/prepare_paper_data.R simulate --output-dir data/simulated --dry-run
Rscript scripts/prepare_paper_data.R real --output-dir data/real --dry-run
```

### Compare methods

Use the batch command in [section 8.1](#81-batch-analysis) with the settings
below. Use fresh output folders for the study. For the four real files,
keep their original filenames and leave `LABEL_KEY` empty so each file uses
its own label column. Set `LABEL_KEY=Group` for simulations.

| Comparison | `DIMS` | `METHODS` |
|---|---|---|
| 2D | `2` | `"pca tsne umap phate pacmap localpacmap scvi ldvae cellvgae"` |
| 20D | `20` | `"pca umap scvi ldvae cellvgae"` |
| Other dimensions | `"32 50"` | `"pca umap scvi ldvae cellvgae"` |
| Method defaults | `""` | `"pca tsne umap phate pacmap localpacmap scvi ldvae cellvgae scgnn"` |

Keep real and simulated results in separate folders. The study uses
`benchmark` mode, up to 2,000 HVGs, a sampling limit of 1,000 cells,
seed 2025 and `auto` device selection. To merge both sets of tables, run
`python extract_all_metrics.py --roots results/real results/simulated`.

### Repeat the stability and parameter tests

Use the exact filenames in the [model seed plan](configs/seed_stability.example.json)
and [hyperparameter plan](configs/hyperparameter_sensitivity.paper.json).
Put the five required files together in `data/study_inputs/`.
If you generated the data above, you can link the files without copying them.

```bash
mkdir -p data/study_inputs
ln -s "$PWD"/data/simulated/{de.prob_0.1,de.prob_0.01,Dropout_0.8,cluster_23}.h5ad data/study_inputs/
ln -s "$PWD/data/real/ZeiselBrain_seurat.h5ad" data/study_inputs/
```

The following commands check the inputs. Replace `--dry-run` with `--resume`
to start or continue the experiments.

```bash
python run_seed_stability.py \
  --config configs/seed_stability.example.json \
  --input-dir data/study_inputs --output-root results/seed_stability \
  --external-config external_tools.local.json --dry-run

python run_hyperparameter_sensitivity.py \
  --config configs/hyperparameter_sensitivity.paper.json \
  --input-dir data/study_inputs --output-root results/hp \
  --external-config external_tools.local.json --dry-run
```

- The model seed test runs 15 method and dimension combinations on three
  datasets with five seeds (225 runs). Evaluation stays at seed 2025.
- The parameter test changes one setting at a time on five datasets
  (230 runs). The plan lists every reference value and tested level.
- The model seed test sets seeds for scGNN and CellVGAE explicitly.
  Ordinary runs need `--seed-external-methods` to do this. GPU operations
  and some internal steps can still vary between runs.

### Read the rankings and resource records

The study plots rank methods separately for each dataset and task.
Ties share the average rank. With `N` valid methods, the score is
`1 - (rank - 1) / (N - 1)`. A single valid method receives 1 by convention.

The four structure scores together contribute 50%. ARI and Silhouette each
contribute 25%. The plots calculate the overall score within each dataset
before taking the median across datasets. Use the [plot script](#92-create-figures)
for these rankings. `cli.py summarize` calculates a different mean rank.

`method_resource_usage.tsv` records time and peak host memory during the method.
On Linux, scDRBench samples the main process and its child processes every 0.2 seconds.
Check `monitor_scope` for the measurement used. Memory columns ending in
`_mb` use MiB and exclude GPU memory. The batch script also records the whole
command with GNU time. Its peak memory uses a different measurement.

For CellVGAE, the [graph correction](docs/CellVGAE_fixes.md) uses cell indices
to connect neighbors in the Scanpy graph. The original code used distances
as cell indices. The fix runs in memory and leaves the installed package unchanged.

Keep your input files, cell order, seeds, run settings and software versions.
See [environment records](environment-locks/), [installation details](docs/environments.md)
and [previous software checks](repository_validation.md).

## Troubleshooting

| Problem | What to do |
|---|---|
| Annoy fails to build | Before the main pip step, run `conda install -n scDRBench_env -c conda-forge python-annoy=1.17.3`. |
| `external.config` warning | Main methods can run without this file. For extra methods, [configure the installed environments](#34-configure-external-environments). |
| Conda cannot find an environment | Run `conda env list` and check the names. Disable unused environments with `""` in section 3.4. |
| scGNN cannot import NumPy | Complete step 2 under scGNN in section 3.3. |
| The program cannot find counts | Check `adata.layers`. Use `--create-counts-if-missing` only if `.X` holds raw counts. |
| ARI or Silhouette is missing | Check the exact spelling of `--label-key`, missing labels and the number of cell types. |
| Trustworthiness or Continuity is missing | Request `trustworthiness_continuity` and use at least 61 evaluation cells. |
| A dimension is rejected | Check the selected methods. Use 128 for scGNN. |
| The run uses too much memory | Run one method at a time. For large datasets, check available RAM before running methods that convert sparse data to dense arrays. |
| The extractor finds no scores | Point `--roots` to the parent of `2D/` or `20D/`. Check the folder layout in section 8.1. |
| The plot cannot verify the data type | Set `--data-type` when running the method and use the matching plot option in section 9.2. |

<details>
<summary>Where to find the main files</summary>

| File or folder | Purpose |
|---|---|
| `cli.py` | Run methods, check the installation and plot saved coordinates |
| `benchmark/`, `methods/` | Run each method and save results |
| `preprocessing/`, `metrics/` | Prepare the data and calculate scores |
| `examples/`, `configs/` | Small examples and study plans |
| `scripts/` | Prepare data and configure environments |
| `tests/` | Check the installation and results |
| `docs/` | Read the detailed guides |

</details>

## Citation and license

Cite scDRBench with its repository URL and release tag or commit ID.
Credit the methods, datasets and data packages you used.
See [citation guidance](docs/CITATION.md).

The [MIT license](LICENSE) covers scDRBench's own code. Third-party software
and datasets have their own terms. See [scGNN's license](scGNN-master/LICENCE),
[CellVGAE's license](docs/licenses/CellVGAE-MIT.txt) and
[third-party notices](THIRD_PARTY_NOTICES.md).
