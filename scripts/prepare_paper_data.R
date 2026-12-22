#!/usr/bin/env Rscript
# Portable IO entry point. Scientific expressions remain in the unmodified originals.
args <- commandArgs(trailingOnly = TRUE)
usage <- function() cat(paste(
  "Usage: Rscript scripts/prepare_paper_data.R <simulate|real|convert-sim>",
  "       --output-dir PATH [--input-dir RDS_DIRECTORY] [--dry-run]",
  "simulate: generate the original 19 Splat conditions, save RDS, export H5AD.",
  "real: download and QC the original four datasets, export H5AD.",
  "convert-sim: export existing Splat RDS files without regeneration.",
  "Output directory must be new or empty. --dry-run parses sources only.",
  sep = "\n"), "\n")
if (length(args) == 0L || any(args %in% c("--help", "-h"))) {
  usage()
  quit(status = 0L)
}
mode <- args[[1L]]
if (!mode %in% c("simulate", "real", "convert-sim")) stop("Unknown mode: ", mode)
output_dir <- input_dir <- NULL
dry_run <- FALSE
i <- 2L
while (i <= length(args)) {
  option <- args[[i]]
  if (option == "--dry-run") {
    if (dry_run) stop("Repeated --dry-run")
    dry_run <- TRUE
    i <- i + 1L
  } else if (option %in% c("--output-dir", "--input-dir")) {
    if (i == length(args) || startsWith(args[[i + 1L]], "--")) stop("Missing value for ", option)
    if (option == "--output-dir") {
      if (!is.null(output_dir)) stop("Repeated --output-dir")
      output_dir <- args[[i + 1L]]
    } else {
      if (!is.null(input_dir)) stop("Repeated --input-dir")
      input_dir <- args[[i + 1L]]
    }
    i <- i + 2L
  } else stop("Unknown option: ", option)
}
if (is.null(output_dir) || !nzchar(output_dir)) stop("--output-dir is required")
if (mode == "convert-sim" && (is.null(input_dir) || !dir.exists(input_dir))) {
  stop("convert-sim requires an existing --input-dir")
}
if (mode != "convert-sim" && !is.null(input_dir)) stop("--input-dir is only for convert-sim")
if (file.exists(output_dir) && !dir.exists(output_dir)) stop("Output path is a file")
if (dir.exists(output_dir) && length(list.files(output_dir, all.files = TRUE, no.. = TRUE))) {
  stop("Output directory is not empty; choose a fresh directory: ", output_dir)
}
command <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", command, value = TRUE)
if (length(script_arg) != 1L) stop("Cannot resolve this Rscript path")
root <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)))
sim_path <- file.path(root, "reproducibility", "original_R", "simulate data.R")
real_path <- file.path(root, "reproducibility", "original_R", "scRNAseq(1).R")
sim <- parse(sim_path, encoding = "UTF-8", keep.source = FALSE)
real <- parse(real_path, encoding = "UTF-8", keep.source = FALSE)
# Split the original simulation script exactly at the conversion-stage library call.
boundary <- which(vapply(sim, function(x) identical(x, quote(library(SingleCellExperiment))), logical(1)))
if (length(boundary) != 1L) stop("Original simulation conversion boundary changed")
object_names <- c(
  "sim_data_3", "sim_data_8", "sim_data_13", "sim_data_18", "sim_data_23",
  "Cells_100", "Cells_1000", "Cells_5000", "Cells_50000", "Cells_100000",
  "Gene_100", "Gene_1000", "Gene_10000",
  "de.prob_0.01", "de.prob_0.1", "de.prob_0.3",
  "Dropout_0.2", "Dropout_0.5", "Dropout_0.8")
file_stems <- sub("^sim_data_", "cluster_", object_names)
real_stems <- c("ZilionisLung_seurat", "BacherTCell_seurat", "ZeiselBrain_seurat", "BunisHSPC_seurat")
if (mode == "convert-sim") {
  input_dir <- normalizePath(input_dir, mustWork = TRUE)
  rds <- sort(list.files(input_dir, pattern = "\\.rds$", full.names = TRUE))
  if (!length(rds)) stop("No .rds files found in --input-dir")
  expected <- paste0(tools::file_path_sans_ext(basename(rds)), ".h5ad")
} else expected <- paste0(if (mode == "simulate") file_stems else real_stems, ".h5ad")
cat("Mode:", mode, "\nOutput:", output_dir, "\nExpected H5AD files:\n")
cat(paste(expected, collapse = "\n"), "\n")
if (dry_run) {
  cat("DRY RUN: originals parsed; no package loads, downloads, generation or writes.\n")
  quit(status = 0L)
}
required <- unique(c("SingleCellExperiment", "anndataR", "rhdf5",
  if (mode == "simulate") c("splatter", "dplyr"),
  if (mode == "real") c("Seurat", "scRNAseq", "Matrix")))
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R dependencies: ", paste(missing, collapse = ", "))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir, mustWork = TRUE)
capture.output(sessionInfo(), file = file.path(output_dir, "R_session_before.txt"))
write.csv(data.frame(package = required, version = vapply(required, function(p) as.character(packageVersion(p)), character(1))),
  file.path(output_dir, "R_package_versions.csv"), row.names = FALSE)
write.csv(data.frame(file = basename(c(sim_path, real_path)), md5 = unname(tools::md5sum(c(sim_path, real_path)))),
  file.path(output_dir, "source_md5.csv"), row.names = FALSE)
# Only directory assignments are overridden; all other parsed expressions run unchanged.
evaluate_original <- function(expressions, env) {
  for (expr in expressions) {
    directory_assignment <- is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
      is.symbol(expr[[2L]]) && as.character(expr[[2L]]) %in% c("input_dir", "output_dir")
    if (!directory_assignment) eval(expr, envir = env)
  }
}
env <- new.env(parent = globalenv())
env$output_dir <- output_dir
if (mode == "simulate") {
  # This retains the original all-condition memory footprint and original seed/parameters.
  evaluate_original(sim[seq_len(boundary - 1L)], env)
  env$input_dir <- file.path(output_dir, "rds")
  dir.create(env$input_dir)
  for (j in seq_along(object_names)) {
    saveRDS(get(object_names[[j]], envir = env, inherits = FALSE),
      file.path(env$input_dir, paste0(file_stems[[j]], ".rds")))
  }
  params_list <- splatter::getParams(env$params, names = methods::slotNames(env$params))
  write.csv(data.frame(parameter = names(params_list),
    value = vapply(params_list, function(x) paste(x, collapse = ";"), character(1))),
    file.path(output_dir, "Splat_base_parameters.csv"), row.names = FALSE)
  evaluate_original(sim[boundary:length(sim)], env)
} else if (mode == "convert-sim") {
  env$input_dir <- input_dir
  evaluate_original(sim[boundary:length(sim)], env)
} else {
  evaluate_original(real, env)
  # Original export function is defined, but original invocation lines were commented out.
  for (stem in real_stems) env$write_seurat_h5ad(get(stem, envir = env, inherits = FALSE), paste0(stem, ".h5ad"))
  write.csv(env$dimension_summary, file.path(output_dir, "real_dimension_summary.csv"), row.names = FALSE)
  write.csv(env$qc_removal_summary, file.path(output_dir, "real_qc_diagnostics.csv"), row.names = FALSE)
}
paths <- file.path(output_dir, expected)
if (!all(file.exists(paths))) stop("Missing expected H5AD outputs: ", paste(expected[!file.exists(paths)], collapse = ", "))
write.csv(data.frame(file = expected, bytes = file.info(paths)$size, md5 = unname(tools::md5sum(paths))),
  file.path(output_dir, "h5ad_manifest.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(output_dir, "R_session_after.txt"))
writeLines("Completed all expected H5AD exports.", file.path(output_dir, "SUCCESS.txt"))
cat("Completed:", length(expected), "H5AD files\n")
