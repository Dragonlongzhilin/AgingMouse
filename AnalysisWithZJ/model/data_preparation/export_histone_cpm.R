#' @description Rebuild age-group CPM for one cell type and one histone mark.
#' Dependency: data.table.
#' Usage: Rscript export_histone_cpm.R CELLTYPE_ID MARK
#' Inputs: V3 sample tables, bin coordinates, raw counts, and frozen age-group CPM.
#' Output: results/validation/model_inputs/CELLTYPE_ID/histone_export/MARK__CELLTYPE_ID.tsv.gz.

suppressPackageStartupMessages(library(data.table))
setDTthreads(4)

#### ---- Inputs, settings, and output ---- ####

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript export_histone_cpm.R CELLTYPE_ID MARK")
}
requested_cell <- args[[1]]
requested_mark <- args[[2]]
resolutions <- c(H3K27ac = 1000L, H3K4me3 = 1000L, H3K4me1 = 1000L,
                 H3K36me3 = 10000L, H3K27me3 = 10000L, H3K9me3 = 10000L)
stopifnot(requested_mark %in% names(resolutions))
project <- normalizePath(".")
stopifnot(basename(project) == "pairedtag_code_organization")
common <- file.path(dirname(project), "pairtag_model/output/EpiAging_AT_v3_dual5fold/00_common")
output <- file.path(project, "results/validation/model_inputs", requested_cell, "histone_export")
name <- paste0(requested_mark, "__", requested_cell, ".tsv.gz")
sample_pattern <- "^([^:]+):(.+)_(Old|Young)_(mouse[^_]+)_(.+)$"

#### ---- Load bin counts and determine the biological sample groups ---- ####

registry <- fread(file.path(common, "celltype_registry.tsv"))
manifest <- fread(file.path(common, "input_manifest.tsv"))

cell <- registry[registry$celltype_id == requested_cell]
stopifnot(nrow(cell) == 1L, cell$include, cell[[paste0(requested_mark, "_present")]])
counts_path <- manifest[role == paste0(requested_mark, "_counts"), path]
stopifnot(length(counts_path) == 1L)
counts <- readRDS(counts_path)
samples <- fread(file.path(common, paste0("samples_", requested_mark, ".tsv")))
features <- fread(file.path(common, "bin_coordinates", paste0(requested_mark, ".tsv.gz")))
stopifnot(is.matrix(counts), is.numeric(counts), !anyDuplicated(rownames(counts)))
stopifnot(identical(samples$sample, colnames(counts)), identical(features$feature_id, rownames(counts)))

sample_parts <- regmatches(colnames(counts), regexec(sample_pattern, colnames(counts)))
stopifnot(all(lengths(sample_parts) == 6L))
sample_parts <- do.call(rbind, sample_parts)
cell_name <- gsub("[[:space:]-]+", "_", gsub("/", "", trimws(sample_parts[, 3]), fixed = TRUE))
celltype_key <- paste(tolower(sample_parts[, 2]), cell_name, sep = "_")
sample_ages <- sample_parts[, 4]
stopifnot(identical(celltype_key, samples$celltype_id), identical(sample_ages, samples$age))
young <- which(celltype_key == requested_cell & sample_ages == "Young")
old <- which(celltype_key == requested_cell & sample_ages == "Old")
stopifnot(length(young) > 0L, length(old) > 0L)

#### ---- Normalize each sample using all bins, then average per age ---- ####

library_size <- colSums(counts)
stopifnot(all(is.finite(library_size)), all(library_size > 0))
stopifnot(isTRUE(all.equal(library_size, setNames(samples$library_size, samples$sample))))
age_mean_cpm <- function(columns) {
  age_mean <- numeric(nrow(counts))
  for (column in columns) {
    age_mean <- age_mean + counts[, column] / library_size[[column]] * 1e6 / length(columns)
  }
  age_mean
}
cpm <- data.table(feature_id = rownames(counts), m3 = age_mean_cpm(young), m27 = age_mean_cpm(old))
stopifnot(abs(sum(cpm$m3) - 1e6) < 1e-5, abs(sum(cpm$m27) - 1e6) < 1e-5)

#### ---- Compare CPM values with the frozen export ---- ####

reference <- fread(file.path(common, "export/histone_raw", name))
stopifnot(identical(cpm$feature_id, reference$feature_id))
for (age in c("m3", "m27")) {
  stopifnot(isTRUE(all.equal(cpm[[age]], reference[[age]], tolerance = 1e-14)))
}

#### ---- Save the verified CPM table ---- ####

dir.create(output, recursive = TRUE, showWarnings = FALSE)
fwrite(cpm, file.path(output, name), sep = "\t", na = "NA")
cat(sprintf("%s / %s: %d bins, %d Young and %d Old samples; frozen CPM values match.\n",
            requested_cell, requested_mark, nrow(cpm), length(young), length(old)))
