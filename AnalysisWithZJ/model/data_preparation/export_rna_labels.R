#' @description Export the RNA classes and sample counts used to build model inputs.
#' The gene filters and class encoding match the frozen V3 dataset export.
#' Dependency: data.table and sha256sum.
#' Usage: Rscript export_rna_labels.R CELLTYPE_ID
#' Inputs: V3 registry and manifest, RNA edgeR results, and frozen RNA exports.
#' Outputs: compressed labels and counts plus source_provenance.tsv under
#' results/validation/model_inputs/CELLTYPE_ID/rna_export.

suppressPackageStartupMessages(library(data.table))
setDTthreads(4)

#### ---- Inputs, settings, and outputs ---- ####

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript export_rna_labels.R CELLTYPE_ID")
}
requested_cell <- args[[1]]
project <- normalizePath(".")
model <- "/storage/zhangyanxiaoLab/suzhuojie/projects/pairtag_model"
common <- file.path(model, "output/EpiAging_AT_v3_dual5fold/00_common")
baseline <- file.path(common, "export/rna_raw")
label_file <- paste0("RNA_LABEL__", requested_cell, ".tsv.gz")
counts_file <- paste0("RNA__", requested_cell, ".tsv.gz")
output <- file.path(project, "results/validation/model_inputs", requested_cell, "rna_export")
fdr_cutoff <- 0.05
logfc_cutoff <- 0.3

#### ---- Read RNA differential expression and matched samples ---- ####

registry <- fread(file.path(common, "celltype_registry.tsv"))
input_manifest <- fread(file.path(common, "input_manifest.tsv"))
stopifnot(basename(project) == "pairedtag_code_organization")
stopifnot(grepl("^[A-Za-z0-9_]+$", requested_cell))
cell <- registry[registry$celltype_id == requested_cell]
stopifnot(nrow(cell) == 1L, cell$include, cell$RNA_present)
rna_paths <- input_manifest[grepl("/RNA[.]edgeR[.]list[.]rds$", path), path]
stopifnot(length(rna_paths) == 1L, file.exists(rna_paths))

rna <- readRDS(rna_paths[[1]])
expression <- as.data.frame(rna[[cell$tissue_source]][[cell$celltype_source]])
sample_columns <- grep("-(Old|Young)-mouse[^-]+-.+$", names(expression), value = TRUE)
stopifnot(length(sample_columns) > 0L, !anyDuplicated(rownames(expression)))
stopifnot(all(c("fdr", "logFC") %in% names(expression)))

#### ---- Assign the frozen classes and assemble the export tables ---- ####

frozen_labels <- fread(file.path(baseline, label_file), na.strings = "NA")
stopifnot(identical(rownames(expression), frozen_labels$gene_id))

# The source RDS once included the original display annotation named type.
# Retain that annotation from the frozen export when absent from the current RDS.
annotation_from_rds <- "type" %in% names(expression)
source_type <- if (annotation_from_rds) as.character(expression$type) else frozen_labels$source_type
missing_stats <- is.na(expression$fdr) | is.na(expression$logFC)
labels <- rep("unchanged", nrow(expression))
significant <- !missing_stats & expression$fdr < fdr_cutoff
labels[significant & expression$logFC > logfc_cutoff] <- "up"
labels[significant & expression$logFC < -logfc_cutoff] <- "down"
export <- data.table(
  gene_id = rownames(expression),
  logFC = expression$logFC,
  fdr = expression$fdr,
  type = labels,
  label = match(labels, c("unchanged", "up", "down")) - 1L,
  source_type = source_type,
  missing_rna_stat = missing_stats
)
sample_counts <- data.table(gene_id = rownames(expression), expression[, sample_columns, drop = FALSE])

#### ---- Verify labels and counts against the frozen export ---- ####

compare_export <- function(table, file) {
  expected <- fread(file.path(baseline, file), na.strings = "NA")
  stopifnot(identical(names(table), names(expected)))
  for (column in names(table)) {
    observed <- table[[column]]
    reference <- expected[[column]]
    equal <- if (is.numeric(observed) && is.numeric(reference)) {
      isTRUE(all.equal(observed, reference, tolerance = 1e-14))
    } else if (is.logical(observed)) {
      identical(observed, as.logical(reference))
    } else {
      identical(as.character(observed), as.character(reference))
    }
    if (!equal) stop("Frozen export differs in ", file, " column ", column)
  }
}

compare_export(export, label_file)
compare_export(sample_counts, counts_file)

#### ---- Save the verified tables ---- ####

dir.create(output, recursive = TRUE, showWarnings = FALSE)
fwrite(export, file.path(output, label_file), sep = "\t", na = "NA")
fwrite(sample_counts, file.path(output, counts_file), sep = "\t", na = "NA")
source_digest <- system2("sha256sum", shQuote(rna_paths[[1]]), stdout = TRUE)
source_digest <- strsplit(source_digest[[1]], "[[:space:]]+")[[1]][[1]]
fwrite(data.table(
  source_rds = rna_paths,
  current_sha256 = source_digest,
  frozen_sha256 = input_manifest[path == rna_paths[[1]], sha256],
  source_type_origin = if (annotation_from_rds) rna_paths[[1]] else file.path(baseline, label_file)
), file.path(output, "source_provenance.tsv"), sep = "\t")
cat(sprintf("%s: %d genes and %d sample columns match the frozen RNA export.\n",
            requested_cell, nrow(export), length(sample_columns)))
