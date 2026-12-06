#!/usr/local/bin/Rscript

# Compare count pooling with the equal-weight mean of cis/trans log2 age effects.
# Use data.table, ComplexHeatmap, circlize, grid and Cairo graphics.
# Read the paired cis and trans count/effect TSVs and the cis window order for tie breaking.
# Accept six contact pairs and 23 cell types at 10 kb resolution, with a 10–40 Mb cis window.
# Write the count and effect tables plus PDF/PNG heatmaps to count_weighted/
# and mean_log2_effect/ under STAGING_OUTPUT_ROOT.

suppressPackageStartupMessages(library(data.table))

# ---- Define the shared heatmap renderer ----

draw_combined_effect_heatmap <- function(values, figure_base, method_label) {
  paths <- paste0(figure_base, c(".png", ".pdf"))
  if (any(file.exists(paths))) {
    stop("Staging output already contains a requested figure", call. = FALSE)
  }
  paint <- values
  paint[!is.finite(paint)] <- NA_real_
  breaks <- c(-0.75, -0.20, 0, 0.20, 0.75)
  colors <- circlize::colorRamp2(
    breaks, c("#0000FF", "#9999FF", "#FFFFFF", "#FF9999", "#FF0000")
  )
  title <- paste(c(
    "H3K9me3 cis + trans contact proportions",
    method_label,
    "23 cell types | brain regions pooled",
    if (anyNA(paint)) "Grey: unavailable effect"
  ), collapse = "\n")

  draw_one <- function(path, format) {
    if (format == "png") {
      grDevices::png(path, width = 6, height = 9, units = "in", res = 300,
                     type = "cairo", bg = "white")
    } else {
      grDevices::cairo_pdf(path, width = 6, height = 9, bg = "white")
    }
    on.exit(grDevices::dev.off())
    heatmap <- ComplexHeatmap::Heatmap(
      paint, name = "log2(18mo / 8wk)", col = colors, na_col = "#D4D4D4",
      cluster_rows = FALSE, cluster_columns = FALSE,
      show_row_dend = FALSE, show_column_dend = FALSE,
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
    drawn <- ComplexHeatmap::draw(
      heatmap, column_title = title, column_title_gp = grid::gpar(fontsize = 10, fontface = "bold"),
      heatmap_legend_side = "bottom", padding = grid::unit(c(5, 4, 5, 4), "mm")
    )
    if (!identical(ComplexHeatmap::column_order(drawn), seq_len(ncol(paint))) ||
        !identical(ComplexHeatmap::row_order(drawn), seq_len(nrow(paint)))) {
      stop("Rendered heatmap changed the supplied row or column order", call. = FALSE)
    }
  }

  draw_one(paths[1L], "png")
  draw_one(paths[2L], "pdf")
  invisible(paths)
}

# ---- Inputs and analysis settings ----

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L || !all(file.exists(args[1:5])) || !dir.exists(args[6L])) {
  stop("Usage: summarize_plot_combined_effects.R CIS_COUNTS TRANS_COUNTS ",
       "CIS_EFFECTS TRANS_EFFECTS TIE_BREAK_ORDER STAGING_OUTPUT_ROOT", call. = FALSE)
}

ages <- c("8wk", "18mo")
pairs <- c("C1-C1", "C2-C2", "Other-Other", "C1-C2", "C1-Other", "C2-Other")
n_types <- 23L
age_keys <- c("cell_type", "age")
effect_keys <- c("cell_type", "pair")
count_keys <- c(age_keys, "pair")

# ---- Read and validate the source tables ----

same_numeric <- function(actual, reference) {
  all((is.na(actual) & is.na(reference)) |
      (is.infinite(actual) & is.infinite(reference) & actual == reference) |
      (is.finite(actual) & is.finite(reference) & abs(actual - reference) <= 1e-12))
}

read_counts <- function(path, component, scope) {
  count_col <- paste0(component, "_count")
  total_col <- paste0("total_", component, "_count")
  numbers <- c("n_cells", count_col, total_col)
  required <- c(count_keys, numbers, "proportion", names(scope))
  values <- fread(path, sep = "\t", select = required,
                  colClasses = list(character = count_keys, numeric = c(numbers, "proportion")))
  if (!all(required %chin% names(values)) ||
      nrow(values) != n_types * length(ages) * length(pairs) ||
      anyNA(values[, ..count_keys]) || any(!nzchar(values$cell_type)) ||
      uniqueN(values$cell_type) != n_types || !setequal(values$age, ages) ||
      !setequal(values$pair, pairs) || anyDuplicated(values, by = count_keys) ||
      !all(vapply(names(scope), function(column) {
        all(!is.na(values[[column]]) & values[[column]] == scope[[column]])
      }, logical(1)))) {
    stop("Incomplete 23-type, two-age, six-pair counts or incorrect input scope in ", path,
         call. = FALSE)
  }
  for (field in numbers) {
    x <- values[[field]]
    if (!is.numeric(x) || any(!is.finite(x) | x < 0 | x >= 2^53 | x != floor(x))) {
      stop("Invalid integer field ", field, " in ", path, call. = FALSE)
    }
  }
  groups <- values[, .(
    n_cells = first(n_cells), cell_count_values = uniqueN(n_cells),
    reported_total = first(get(total_col)), total_values = uniqueN(get(total_col)),
    pair_sum = sum(get(count_col))
  ), by = age_keys]
  if (nrow(groups) != n_types * length(ages) || any(groups$n_cells < 1L) ||
      sum(groups$n_cells) != 28557L || any(groups$cell_count_values != 1L) ||
      any(groups$total_values != 1L | groups$reported_total != groups$pair_sum)) {
    stop("Nucleus inventory or pair-count conservation failed in ", path, call. = FALSE)
  }
  expected_proportion <- fifelse(values[[total_col]] > 0,
                                 values[[count_col]] / values[[total_col]], NA_real_)
  if (!is.numeric(values$proportion) || !same_numeric(expected_proportion, values$proportion)) {
    stop("Input proportions disagree with counts in ", path, call. = FALSE)
  }
  values[, c(names(scope), "proportion") := NULL]
  values[, (paste0(component, "_proportion")) := expected_proportion]
  values
}

age_effects <- function(counts, total_col, proportion_col) {
  fields <- c("n_cells", total_col, proportion_col)
  output <- dcast(counts, cell_type + pair ~ age, value.var = fields)
  setnames(output, c(paste0(fields, "_8wk"), paste0(fields, "_18mo")),
           c("young_nuclei", "young_total", "young_proportion",
             "old_nuclei", "old_total", "old_proportion"))
  output[, status := fcase(
    young_total == 0 | old_total == 0, "zero_total",
    young_proportion == 0 & old_proportion == 0, "both_ages_zero",
    young_proportion == 0, "young_zero",
    old_proportion == 0, "old_zero",
    default = "finite"
  )]
  output[, log2_old_young := NA_real_]
  output[status == "finite", log2_old_young := log2(old_proportion / young_proportion)]
  output[status == "young_zero", log2_old_young := Inf]
  output[status == "old_zero", log2_old_young := -Inf]
  output
}

read_effects <- function(path, counts, component) {
  required <- c(effect_keys, "young_nuclei", "old_nuclei", "young_proportion", "old_proportion",
                "log2_old_young", "status")
  observed <- fread(path, sep = "\t", select = required,
                    colClasses = list(character = c(effect_keys, "status"),
                                      numeric = setdiff(required, c(effect_keys, "status"))))
  if (!all(required %chin% names(observed)) || nrow(observed) != n_types * length(pairs) ||
      anyDuplicated(observed, by = effect_keys) ||
      anyNA(observed[, .(cell_type, pair, young_nuclei, old_nuclei, status)])) {
    stop("Expected one reported effect per cell type and pair in ", path, call. = FALSE)
  }
  calculated <- age_effects(counts, paste0("total_", component, "_count"),
                           paste0(component, "_proportion"))
  aligned <- merge(observed, calculated, by = effect_keys, suffixes = c("_input", "_calc"))
  below_cis_coverage <- component == "cis" & aligned$status_input %chin%
    c("insufficient_common_coverage", "insufficient_defined_layers")
  expected <- aligned$log2_old_young_calc
  expected[below_cis_coverage] <- NA_real_
  if (nrow(aligned) != nrow(calculated) ||
      any(aligned$young_nuclei_input != aligned$young_nuclei_calc |
          aligned$old_nuclei_input != aligned$old_nuclei_calc) ||
      !same_numeric(aligned$young_proportion_input, aligned$young_proportion_calc) ||
      !same_numeric(aligned$old_proportion_input, aligned$old_proportion_calc) ||
      any(aligned$status_input != aligned$status_calc & !below_cis_coverage) ||
      !same_numeric(aligned$log2_old_young_input, expected)) {
    stop("Reported effects or nuclei disagree with count-derived values in ", path, call. = FALSE)
  }
  observed[, c(effect_keys, "log2_old_young", "status"), with = FALSE]
}

# ---- Pool cis and trans counts before comparing ages ----

cis <- read_counts(args[1L], "cis",
                   c(distance_width_bp = 10000, min_distance_bp = 10000000,
                     max_distance_bp = 40000000))
trans <- read_counts(args[2L], "trans", c(bin_size_bp = 10000))
counts <- merge(cis, trans, by = count_keys, suffixes = c("_cis", "_trans"))
if (nrow(counts) != nrow(cis) || any(counts$n_cells_cis != counts$n_cells_trans)) {
  stop("Cis/trans cohort, age, pair or nucleus counts disagree", call. = FALSE)
}
setnames(counts, "n_cells_cis", "n_cells")
counts[, n_cells_trans := NULL]
counts[, combined_count := cis_count + trans_count]
counts[, combined_total := total_cis_count + total_trans_count]
if (any(counts$combined_total >= 2^53)) {
  stop("Combined integer counts exceed exact numeric range", call. = FALSE)
}
counts[, c("cis_weight", "trans_weight", "combined_proportion") := list(
  fifelse(combined_total > 0, total_cis_count / combined_total, NA_real_),
  fifelse(combined_total > 0, total_trans_count / combined_total, NA_real_),
  fifelse(combined_total > 0, combined_count / combined_total, NA_real_)
)]
conservation <- counts[, .(pair_sum = sum(combined_count), total = first(combined_total),
                           proportion_sum = sum(combined_proportion)), by = age_keys]
if (any(conservation$pair_sum != conservation$total) ||
    any(abs(conservation[total > 0, proportion_sum] - 1) > 1e-12) ||
    any(counts[combined_total > 0, abs(cis_weight + trans_weight - 1)] > 1e-12)) {
  stop("Combined count, proportion or weight conservation failed", call. = FALSE)
}

weighted <- age_effects(counts, "combined_total", "combined_proportion")
setnames(weighted, c("young_total", "old_total"), c("young_combined_total", "old_combined_total"))

# ---- Average the two finite log2 age effects with equal weights ----

cis_effects <- read_effects(args[3L], cis, "cis")
trans_effects <- read_effects(args[4L], trans, "trans")
mean_effect <- merge(cis_effects, trans_effects, by = effect_keys, suffixes = c("_cis", "_trans"))
setnames(mean_effect, c("log2_old_young_cis", "log2_old_young_trans", "status_cis", "status_trans"),
         c("cis_log2_old_young", "trans_log2_old_young", "cis_status", "trans_status"))
if (nrow(mean_effect) != n_types * length(pairs)) {
  stop("Expected 138 shared cis/trans effect keys", call. = FALSE)
}
mean_effect[, status := fifelse(is.finite(cis_log2_old_young) & is.finite(trans_log2_old_young),
                                "finite", "nonfinite_component")]
mean_effect[, log2_old_young := NA_real_]
mean_effect[status == "finite", log2_old_young := (cis_log2_old_young + trans_log2_old_young) / 2]

# ---- Order each heatmap by C1-C1 effect ----

# Use the cis window order for ties.
column_map <- fread(args[5L], sep = "\t", select = c("column_order", "cell_type"),
                    colClasses = list(character = "cell_type", integer = "column_order"))
if (!all(c("cell_type", "column_order") %chin% names(column_map)) ||
    nrow(column_map) != n_types || anyNA(column_map) || anyDuplicated(column_map$cell_type) ||
    !setequal(column_map$cell_type, counts$cell_type) ||
    !setequal(column_map$column_order, seq_len(n_types))) {
  stop("Invalid reference column order for the 23 cell types", call. = FALSE)
}
setorder(column_map, column_order)
order_by_c1_c1 <- function(effects, reference_order) {
  anchors <- effects[pair == "C1-C1", .(cell_type, log2_old_young)]
  rank_values <- anchors$log2_old_young
  rank_values[!is.finite(rank_values)] <- NA_real_
  tie_break <- match(anchors$cell_type, reference_order)
  cell_order <- anchors$cell_type[order(rank_values, tie_break, na.last = TRUE, method = "radix")]
  effects[, c("column_order", "pair_order") := list(match(cell_type, cell_order), match(pair, pairs))]
  setorder(effects, column_order, pair_order)
  effects[, pair_order := NULL]
  cell_order
}
weighted_order <- order_by_c1_c1(weighted, column_map$cell_type)
mean_order <- order_by_c1_c1(mean_effect, column_map$cell_type)
counts[, c("column_order", "age_order", "pair_order") :=
         list(match(cell_type, weighted_order), match(age, ages), match(pair, pairs))]
setorder(counts, column_order, age_order, pair_order)

# ---- Save verified effect tables and heatmaps ----

count_file <- file.path("count_weighted", "tables", "cell_type_pooled_cis_trans_combined_counts.tsv")
weighted_file <- file.path("count_weighted", "tables",
                           "cell_type_pooled_cis_trans_count_weighted_effects.tsv")
mean_file <- file.path("mean_log2_effect", "tables", "cell_type_pooled_cis_trans_mean_log2_effects.tsv")
figure_bases <- c(
  file.path("count_weighted", "summary", "H3K9me3_C1_C2_cis_trans_count_weighted_heatmap"),
  file.path("mean_log2_effect", "summary", "H3K9me3_C1_C2_cis_trans_mean_log2_effect_heatmap")
)
table_paths <- file.path(args[6L], c(count_file, weighted_file, mean_file))
figure_bases <- file.path(args[6L], figure_bases)
output_paths <- c(table_paths, paste0(figure_bases, ".png"), paste0(figure_bases, ".pdf"))
if (any(file.exists(output_paths))) {
  stop("Staging output contains an existing deliverable", call. = FALSE)
}
for (directory in unique(dirname(output_paths))) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}
count_columns <- c("cell_type", "age", "n_cells", "pair", "cis_count", "trans_count",
                   "total_cis_count", "total_trans_count", "combined_count", "combined_total",
                   "cis_weight", "trans_weight", "combined_proportion")
setcolorder(weighted, c(effect_keys, "young_nuclei", "old_nuclei", "young_combined_total",
                        "old_combined_total", "young_proportion", "old_proportion",
                        "log2_old_young", "status", "column_order"))
setcolorder(mean_effect, c(effect_keys, "cis_log2_old_young", "trans_log2_old_young",
                           "log2_old_young", "cis_status", "trans_status", "status", "column_order"))
fwrite(counts[, ..count_columns], table_paths[1L], sep = "\t", na = "NA", scipen = 999)
fwrite(weighted, table_paths[2L], sep = "\t", na = "NA")
fwrite(mean_effect, table_paths[3L], sep = "\t", na = "NA")

heatmap_matrix <- function(effects, cell_order) {
  values <- matrix(NA_real_, length(pairs), length(cell_order), dimnames = list(pairs, cell_order))
  values[cbind(match(effects$pair, pairs), effects$column_order)] <- effects$log2_old_young
  values
}
draw_combined_effect_heatmap(heatmap_matrix(weighted, weighted_order), figure_bases[1L],
                             "Contact counts pooled before age comparison")
draw_combined_effect_heatmap(heatmap_matrix(mean_effect, mean_order), figure_bases[2L],
                             "Equal mean of cis and trans log2 effects")

sizes <- file.info(output_paths)$size
if (anyNA(sizes) || any(sizes <= 0)) {
  stop("Expected seven nonempty result files", call. = FALSE)
}
age_inventory <- unique(counts[, .(age, cell_type, n_cells, total_cis_count, total_trans_count)])
print(age_inventory[, .(nuclei = sum(n_cells), cis = sum(total_cis_count),
                       trans = sum(total_trans_count)), by = age])
cat(sprintf("Verified %d joined count rows and %d matched groups; %d finite weighted effects and %d finite mean effects\n",
            nrow(counts), nrow(conservation), sum(is.finite(weighted$log2_old_young)),
            sum(is.finite(mean_effect$log2_old_young))))

cat("Count-weighted C1-C1 order: ", paste(weighted_order, collapse = " | "), "\n", sep = "")
cat("Equal log2 mean C1-C1 order: ", paste(mean_order, collapse = " | "), "\n", sep = "")
