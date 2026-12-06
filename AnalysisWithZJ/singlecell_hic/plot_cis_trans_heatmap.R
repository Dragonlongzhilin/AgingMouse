#!/usr/local/bin/Rscript

# Plot cis and trans contact effects side by side for the same 23 cell types.
# Use data.table, ComplexHeatmap, circlize, grid and Cairo graphics.
# Read the cis and trans effect TSVs. The optional mode sets their shared column order.
# The default clusters using cis effects. Use cis-c1-c1 to sort by the median cis effect
# or cis-window-c1-c1 to sort by the pooled 10–40 Mb cis effect for C1-C1.
# Write the order table to tables/ and the PDF/PNG pair to summary/ in STAGING_OUTPUT_ROOT.

suppressPackageStartupMessages(library(data.table))

# ---- Inputs and ordering settings ----

args <- commandArgs(trailingOnly = TRUE)
ordering_mode <- if (length(args) == 4L) args[4L] else "cis-clustered"
window_cis <- identical(ordering_mode, "cis-window-c1-c1")
sort_by_c1_c1 <- ordering_mode %chin% c("cis-c1-c1", "cis-window-c1-c1")
if (!(length(args) == 3L || sort_by_c1_c1) ||
    !all(file.exists(args[1:2])) || !dir.exists(args[3L])) {
  stop("Usage: plot_cis_trans_heatmap.R CIS_EFFECTS_TSV TRANS_EFFECTS_TSV ",
       "STAGING_OUTPUT_ROOT [cis-c1-c1|cis-window-c1-c1]", call. = FALSE)
}

pair_names <- c("C1-C1", "C2-C2", "Other-Other", "C1-C2", "C1-Other", "C2-Other")
expected_types <- 23L
width_bp <- 10000L

# ---- Read and validate the effect matrices ----

read_effect_matrix <- function(path, value_column, width_column, allow_nonfinite = FALSE) {
  key_columns <- c("cell_type", "pair", width_column)
  required <- c(key_columns, value_column)
  effects <- fread(
    path, sep = "\t", na.strings = "NA", select = required,
    colClasses = list(character = c("cell_type", "pair"),
                      numeric = value_column, integer = width_column)
  )
  if (!all(required %in% names(effects)) ||
      nrow(effects) != expected_types * length(pair_names) ||
      anyNA(effects[, ..key_columns]) || any(!nzchar(effects$cell_type)) ||
      uniqueN(effects$cell_type) != expected_types ||
      !setequal(effects$pair, pair_names) ||
      anyDuplicated(effects, by = c("cell_type", "pair")) ||
      any(effects[[width_column]] != width_bp) ||
      !is.numeric(effects[[value_column]]) ||
      (!allow_nonfinite && any(!is.finite(effects[[value_column]])))) {
    finite_label <- if (allow_nonfinite) "" else "finite "
    stop("Expected 23 cell types and six ", finite_label, "10 kb effects per type in ", path,
         call. = FALSE)
  }
  cell_types <- sort(unique(effects$cell_type), method = "radix")
  values <- matrix(NA_real_, length(pair_names), expected_types,
                   dimnames = list(pair_names, cell_types))
  values[cbind(match(effects$pair, pair_names), match(effects$cell_type, cell_types))] <-
    effects[[value_column]]
  values
}

cis_effect_column <- if (window_cis) "log2_old_young" else "median_log2_old_young"
cis <- read_effect_matrix(args[1L], cis_effect_column, "distance_width_bp", allow_nonfinite = window_cis)
trans <- read_effect_matrix(args[2L], "log2_old_young", "bin_size_bp", allow_nonfinite = window_cis)
if (!identical(colnames(cis), colnames(trans))) {
  stop("Cis and trans must have identical cell-type labels", call. = FALSE)
}

# ---- Apply a shared cell-type order ----

# The matrices start in lexical order, which also breaks ties in the stable ascending sort.
if (sort_by_c1_c1) {
  ordered_columns <- order(cis["C1-C1", ], na.last = TRUE, method = "radix")
  order_file <- if (window_cis) "cell_type_cis_window_c1_c1_order.tsv" else "cell_type_cis_c1_c1_order.tsv"
  figure_suffix <- if (window_cis) "cis_window_C1_C1_ascending" else "cis_C1_C1_ascending"
  cis_metric <- if (window_cis) "pooled-count" else "median"
  order_summary <- sprintf("Sorted %d cell types by raw cis C1-C1 %s effect, ascending",
                           ncol(cis), cis_metric)
} else {
  cis_distances <- dist(t(cis), method = "euclidean")
  ordered_columns <- hclust(cis_distances, method = "complete")$order
  order_file <- "cell_type_cis_cluster_order.tsv"
  figure_suffix <- "cis_clustered"
  order_summary <- sprintf(
    "Clustered %d cell types using %d cis effects per type, Euclidean / complete linkage",
    ncol(cis), length(pair_names)
  )
}
cell_order <- colnames(cis)[ordered_columns]
cis <- cis[, cell_order, drop = FALSE]
trans <- trans[, cell_order, drop = FALSE]

# ---- Prepare both heatmaps with one color scale ----

color_breaks <- c(-0.75, -0.20, 0, 0.20, 0.75)
colors <- circlize::colorRamp2(
  color_breaks, c("#0000FF", "#9999FF", "#FFFFFF", "#FF9999", "#FF0000")
)

make_panel <- function(values, name, title, show_row_labels, show_legend) {
  values[!is.finite(values)] <- NA_real_
  ComplexHeatmap::Heatmap(
    values, name = name, col = colors, na_col = "#D4D4D4",
    cluster_rows = FALSE, cluster_columns = FALSE,
    show_row_dend = FALSE, show_column_dend = FALSE,
    show_row_names = show_row_labels, show_heatmap_legend = show_legend,
    column_title = title, column_title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
    column_names_rot = 90, column_names_gp = grid::gpar(fontsize = 8.5),
    column_names_max_height = grid::unit(42, "mm"),
    row_names_side = "left", row_names_gp = grid::gpar(fontsize = 9, fontface = "bold"),
    height = grid::unit(104, "mm"), rect_gp = grid::gpar(col = "#333333", lwd = 0.7),
    heatmap_legend_param = list(
      title = "log2(18mo / 8wk)", title_position = "topcenter", direction = "horizontal",
      legend_width = grid::unit(66, "mm"), at = color_breaks,
      labels = c("-0.75", "-0.20", "0", "0.20", "0.75")
    )
  )
}

draw_heatmap <- function(path, format) {
  if (format == "png") {
    png(path, width = 12, height = 7.25, units = "in", res = 300, type = "cairo", bg = "white")
  } else {
    cairo_pdf(path, width = 12, height = 7.25, bg = "white")
  }
  on.exit(dev.off())
  cis_subtitle <- if (window_cis) "10-40 Mb | pooled counts, 10 kb bins" else "10-40 Mb | 10 kb steps"
  cis_panel <- make_panel(
    cis, "cis", paste("H3K9me3 cis contact proportions", cis_subtitle, sep = "\n"), TRUE, TRUE
  )
  trans_panel <- make_panel(
    trans, "trans", "H3K9me3 trans contact proportions\n10 kb bins | chr1-chr19", FALSE, FALSE
  )
  shared_title <- "23 cell types pooled across brain regions"
  if (any(!is.finite(cis)) || any(!is.finite(trans))) {
    shared_title <- paste(shared_title, "Grey: unavailable effect", sep = "\n")
  }
  drawn <- ComplexHeatmap::draw(
    cis_panel + trans_panel, ht_gap = grid::unit(8, "mm"), auto_adjust = FALSE,
    column_title = shared_title,
    column_title_gp = grid::gpar(fontsize = 11),
    heatmap_legend_side = "bottom", align_heatmap_legend = "global_center",
    padding = grid::unit(c(5, 4, 5, 4), "mm")
  )
  if (!identical(ComplexHeatmap::column_order(drawn, name = "cis"), seq_along(cell_order)) ||
      !identical(ComplexHeatmap::column_order(drawn, name = "trans"), seq_along(cell_order))) {
    stop("Rendered column positions do not match the shared cis order", call. = FALSE)
  }
  invisible(NULL)
}

# ---- Save the shared order and both figure formats ----

table_dir <- file.path(args[3L], "tables")
figure_dir <- file.path(args[3L], "summary")
dir.create(table_dir, showWarnings = FALSE)
dir.create(figure_dir, showWarnings = FALSE)
order_path <- file.path(table_dir, order_file)
figure_base <- paste0("H3K9me3_C1_C2_cis_trans_aging_heatmap_", figure_suffix)
figure_paths <- file.path(figure_dir, paste0(figure_base, ".", c("png", "pdf")))
if (any(file.exists(c(order_path, figure_paths)))) {
  stop("Staging output already contains a requested file", call. = FALSE)
}

order_table <- data.table(column_order = seq_along(cell_order), cell_type = cell_order)
if (sort_by_c1_c1) {
  sort_column <- paste0("cis_c1_c1_", cis_effect_column)
  order_table[, (sort_column) := unname(cis["C1-C1", ])]
}
fwrite(order_table, order_path, sep = "\t", na = if (window_cis) "NA" else "")
draw_heatmap(figure_paths[1L], "png")
draw_heatmap(figure_paths[2L], "pdf")
cat(order_summary, "\n", sep = "")
cat("Shared left-to-right order: ", paste(cell_order, collapse = " | "), "\n", sep = "")
cat(sprintf("Effects outside the display range: cis %d, trans %d\n",
            sum(is.finite(cis) & abs(cis) > max(color_breaks)),
            sum(is.finite(trans) & abs(trans) > max(color_breaks))))
