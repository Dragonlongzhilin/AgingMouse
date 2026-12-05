#!/usr/local/bin/Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
plot_only <- length(args) == 3L && identical(args[1L], "--plot-only")
if (plot_only) {
  args <- args[-1L]
}
if (length(args) != 2L || !file.exists(args[1L]) || !dir.exists(args[2L])) {
  stop(
    "Usage: 02_summarize_plot.R RAW_COUNTS_TSV STAGING_OUTPUT_ROOT\n",
    "       02_summarize_plot.R --plot-only EFFECTS_TSV STAGING_OUTPUT_ROOT",
    call. = FALSE
  )
}

pairs <- c("C1-C1", "C2-C2", "Other-Other", "C1-C2", "C1-Other", "C2-Other")
expected_types <- 23L
bin_size_bp <- 10000L
figure_dir <- file.path(args[2L], "summary")
figure_base <- "H3K9me3_C1_C2_trans_aging_heatmap_pooled_cell_types"
figure_paths <- file.path(figure_dir, paste0(figure_base, ".", c("png", "pdf")))
if (any(file.exists(figure_paths))) {
  stop("Staging output already contains a requested figure", call. = FALSE)
}

draw_heatmap <- function(values, path, format) {
  paint <- values
  paint[!is.finite(paint)] <- NA_real_
  breaks <- c(-0.75, -0.20, 0, 0.20, 0.75)
  colors <- circlize::colorRamp2(
    breaks, c("#0000FF", "#9999FF", "#FFFFFF", "#FF9999", "#FF0000")
  )
  title <- paste(c(
    "H3K9me3 trans contact proportions",
    "10 kb bins | chr1-chr19",
    "Brain regions pooled by cell type",
    sprintf("%d cell types", ncol(values)),
    if (anyNA(paint)) "Grey: unavailable effect"
  ), collapse = "\n")

  if (format == "png") {
    png(path, width = 6, height = 9, units = "in", res = 300, type = "cairo", bg = "white")
  } else {
    cairo_pdf(path, width = 6, height = 9, bg = "white")
  }
  on.exit(dev.off())
  heatmap <- ComplexHeatmap::Heatmap(
    paint, name = "log2(18mo / 8wk)", col = colors, na_col = "#D4D4D4",
    cluster_rows = FALSE, cluster_columns = FALSE,
    column_names_rot = 90, column_names_gp = grid::gpar(fontsize = 8.5),
    column_names_max_height = grid::unit(42, "mm"),
    row_names_side = "left", row_names_gp = grid::gpar(fontsize = 9, fontface = "bold"),
    height = grid::unit(118, "mm"), rect_gp = grid::gpar(col = "#333333", lwd = 0.7),
    heatmap_legend_param = list(
      title_position = "topcenter", direction = "horizontal",
      legend_width = grid::unit(66, "mm"), at = breaks,
      labels = c("-0.75", "-0.20", "0", "0.20", "0.75")
    )
  )
  ComplexHeatmap::draw(
    heatmap, column_title = title, column_title_gp = grid::gpar(fontsize = 10, fontface = "bold"),
    heatmap_legend_side = "bottom", padding = grid::unit(c(5, 4, 5, 4), "mm")
  )
  invisible(NULL)
}

if (plot_only) {
  key_columns <- c("cell_type", "pair", "column_order", "bin_size_bp")
  required_columns <- c(key_columns, "log2_old_young")
  effects <- fread(
    args[1L], sep = "\t", na.strings = "NA", select = required_columns,
    colClasses = list(
      character = c("cell_type", "pair"),
      integer = c("column_order", "bin_size_bp"),
      numeric = "log2_old_young"
    )
  )
  if (!all(required_columns %in% names(effects)) ||
      nrow(effects) != expected_types * length(pairs) ||
      anyNA(effects[, ..key_columns]) || any(!nzchar(effects$cell_type)) ||
      !setequal(effects$pair, pairs) || !is.numeric(effects$log2_old_young) ||
      any(effects$bin_size_bp != bin_size_bp) ||
      anyDuplicated(effects, by = c("cell_type", "pair"))) {
    stop("Expected one 10 kb effect for each cell type and pair", call. = FALSE)
  }
  plot_columns <- unique(effects[, .(cell_type, column_order)])
  if (nrow(plot_columns) != expected_types || anyDuplicated(plot_columns$cell_type) ||
      !setequal(plot_columns$column_order, seq_len(expected_types))) {
    stop("Expected a unique saved order for 23 cell types", call. = FALSE)
  }
  setorder(plot_columns, column_order)
  values <- matrix(NA_real_, length(pairs), expected_types,
                   dimnames = list(pairs, plot_columns$cell_type))
  values[cbind(match(effects$pair, pairs), effects$column_order)] <- effects$log2_old_young
  dir.create(figure_dir, showWarnings = FALSE)
  draw_heatmap(values, figure_paths[1L], "png")
  draw_heatmap(values, figure_paths[2L], "pdf")
  cat(sprintf("Redrew %d x %d pooled trans heatmap from saved effects\n",
              nrow(values), ncol(values)))
  quit(save = "no", status = 0L)
}

ages <- c("8wk", "18mo")
expected_nuclei <- 28557L
count_fields <- c("n_cells", "trans_count", "total_trans_count")
required_columns <- c("cell_type", "age", "n_cells", "pair", "trans_count", "total_trans_count")
counts <- fread(
  args[1L], sep = "\t", na.strings = "NA",
  colClasses = list(character = c("cell_type", "age", "pair"), numeric = count_fields)
)
expected_rows <- expected_types * length(ages) * length(pairs)
if (!identical(names(counts), required_columns) || nrow(counts) != expected_rows || anyNA(counts) ||
    any(!nzchar(counts$cell_type)) || uniqueN(counts$cell_type) != expected_types ||
    !setequal(counts$age, ages) || !setequal(counts$pair, pairs) ||
    anyDuplicated(counts, by = c("cell_type", "age", "pair"))) {
  stop("Expected a complete grid of 23 cell types, two ages and six pairs", call. = FALSE)
}
invalid_counts <- vapply(counts[, ..count_fields], function(x) {
  !is.numeric(x) || any(!is.finite(x) | x < 0 | x >= 2^53 | x != floor(x))
}, logical(1))
if (any(invalid_counts) || any(counts$n_cells < 1)) {
  stop("Invalid integer contact count, trans total or nucleus count", call. = FALSE)
}

group_keys <- c("cell_type", "age")
groups <- counts[, .(
  nuclei = unique(n_cells)[1L], n_nucleus_counts = uniqueN(n_cells),
  trans_total = unique(total_trans_count)[1L], n_trans_totals = uniqueN(total_trans_count),
  pair_sum = sum(trans_count)
), by = group_keys]
if (nrow(groups) != expected_types * length(ages) || any(groups$n_nucleus_counts != 1L) ||
    any(groups$n_trans_totals != 1L) || sum(groups$nuclei) != expected_nuclei ||
    any(groups$pair_sum != groups$trans_total)) {
  stop("Nucleus inventory or per-group trans count conservation failed", call. = FALSE)
}
counts[, proportion := NA_real_]
counts[total_trans_count > 0, proportion := trans_count / total_trans_count]
proportion_sums <- counts[total_trans_count > 0, .(proportion_sum = sum(proportion)), by = group_keys]
if (any(abs(proportion_sums$proportion_sum - 1) > 1e-12)) {
  stop("Proportions must sum to one in every group with trans contacts", call. = FALSE)
}

effects <- dcast(
  counts, cell_type + pair ~ age,
  value.var = c("proportion", "n_cells", "total_trans_count")
)
setnames(
  effects,
  c("proportion_8wk", "proportion_18mo", "n_cells_8wk", "n_cells_18mo",
    "total_trans_count_8wk", "total_trans_count_18mo"),
  c("young_proportion", "old_proportion", "young_nuclei", "old_nuclei",
    "young_total_trans_count", "old_total_trans_count")
)
effects[, status := fcase(
  young_total_trans_count == 0 | old_total_trans_count == 0, "zero_total",
  young_proportion == 0 & old_proportion == 0, "both_ages_zero",
  young_proportion == 0, "young_zero",
  old_proportion == 0, "old_zero",
  default = "finite"
)]
effects[, log2_old_young := NA_real_]
effects[status == "finite", log2_old_young := log2(old_proportion / young_proportion)]
effects[status == "young_zero", log2_old_young := Inf]
effects[status == "old_zero", log2_old_young := -Inf]

cell_types <- sort(unique(effects$cell_type), method = "radix")
values <- matrix(NA_real_, nrow = length(pairs), ncol = length(cell_types),
                 dimnames = list(pairs, cell_types))
values[cbind(match(effects$pair, pairs), match(effects$cell_type, cell_types))] <-
  effects$log2_old_young
complete <- which(colSums(is.finite(values)) == length(pairs))
if (length(complete) > 1L) {
  distances <- dist(t(values[, complete, drop = FALSE]), method = "euclidean")
  complete <- complete[hclust(distances, method = "complete")$order]
}
column_order <- c(complete, setdiff(seq_along(cell_types), complete))
values <- values[, column_order, drop = FALSE]
effects[, `:=`(column_order = match(cell_type, colnames(values)), pair_order = match(pair, pairs),
               bin_size_bp = bin_size_bp)]
setorder(effects, column_order, pair_order)
effects[, pair_order := NULL]
setcolorder(effects, c(
  "cell_type", "pair", "young_nuclei", "old_nuclei", "young_total_trans_count",
  "old_total_trans_count", "young_proportion", "old_proportion", "log2_old_young",
  "status", "column_order", "bin_size_bp"
))
counts[, `:=`(age_order = match(age, ages), pair_order = match(pair, pairs),
              bin_size_bp = bin_size_bp)]
setorder(counts, cell_type, age_order, pair_order)
counts[, c("age_order", "pair_order") := NULL]

table_dir <- file.path(args[2L], "tables")
dir.create(table_dir, showWarnings = FALSE)
dir.create(figure_dir, showWarnings = FALSE)
table_paths <- file.path(table_dir, c("cell_type_pooled_trans_counts.tsv",
                                      "cell_type_pooled_trans_heatmap_values.tsv"))
if (any(file.exists(table_paths))) {
  stop("Staging output already contains a requested deliverable", call. = FALSE)
}
fwrite(counts, table_paths[1L], sep = "\t", na = "NA", scipen = 999L)
fwrite(effects, table_paths[2L], sep = "\t", na = "NA", scipen = 999L)
draw_heatmap(values, figure_paths[1L], "png")
draw_heatmap(values, figure_paths[2L], "pdf")
sizes <- file.info(c(table_paths, figure_paths))$size
if (anyNA(sizes) || any(sizes <= 0)) {
  stop("Missing or empty trans output file", call. = FALSE)
}
cat(sprintf("Verified %d counts rows, %d effect rows, %d cell types, %d nuclei\n",
            nrow(counts), nrow(effects), length(cell_types), sum(groups$nuclei)))
cat("Eligible pooled counts by age\n")
print(groups[, .(nuclei = sum(nuclei), trans_contacts = sum(trans_total)), by = age])
cat("Effect status counts\n")
print(effects[, .N, by = status])
cat("Finite effects by pair and sign\n")
print(effects[status == "finite", .(
  decreased = sum(log2_old_young < 0), increased = sum(log2_old_young > 0),
  zero = sum(log2_old_young == 0), minimum = min(log2_old_young), maximum = max(log2_old_young)
), by = pair])
