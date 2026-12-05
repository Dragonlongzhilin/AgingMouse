#!/usr/local/bin/Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
modes <- c("10000", "1000000", "auto", "pooled", "pooled-plot",
           "pooled-combined", "pooled-combined-plot", "pooled-combined-window-plot")
if (length(args) != 3L || !args[3L] %in% modes || !dir.exists(args[2L])) {
  stop("Usage: 03_summarize_plot.R INPUT_TSV EXISTING_OUTPUT_ROOT {",
       paste(modes, collapse = "|"), "}", call. = FALSE)
}

counts_path <- args[1L]
output_root <- args[2L]
mode <- args[3L]
all_groups <- identical(mode, "auto")
pooled_window_plot <- identical(mode, "pooled-combined-window-plot")
pooled_combined <- pooled_window_plot || mode %in% c("pooled-combined", "pooled-combined-plot")
pooled_plot_only <- pooled_window_plot || mode %in% c("pooled-plot", "pooled-combined-plot")
pooled_types <- pooled_combined || mode %in% c("pooled", "pooled-plot")
multiple_groups <- all_groups || pooled_types
distance_width <- if (multiple_groups) 10000L else as.integer(mode)
pooled_table_prefix <- if (pooled_combined) "cell_type_pooled_combined_" else "cell_type_pooled_"
pooled_figure_base <- if (pooled_window_plot) {
  "H3K9me3_C1_C2_cis_aging_heatmap_pooled_combined_window_10_40_Mb"
} else if (pooled_combined) {
  "H3K9me3_C1_C2_cis_aging_heatmap_pooled_combined_cell_types"
} else {
  "H3K9me3_C1_C2_cis_aging_heatmap_pooled_cell_types"
}

annotation_width <- 10000L
min_distance <- 10000000L
max_distance <- 40000000L
min_pool_contacts <- 100L
min_distance_fraction <- 0.8
min_group_fraction <- 0.8
group_cols <- c("region", "cell_type")
ages <- c("8wk", "18mo")
pairs <- c("C1-C1", "C2-C2", "Other-Other", "C1-C2", "C1-Other", "C2-Other")

legacy_breaks <- c(
  seq(-0.2, -0.06, length.out = 40L),
  seq(-0.05, 0.05, length.out = 20L),
  seq(0.06, 0.2, length.out = 40L)
)

draw_cohort_heatmap <- function() {
  region_split <- if (all_groups) {
    region_labels <- gsub("_", "\n", plot_groups$region, fixed = TRUE)
    factor(region_labels, levels = unique(region_labels))
  }
  cell_font <- if (pooled_types) 8.5 else 10
  pair_font <- if (pooled_types) 9 else 12
  title_font <- if (pooled_types) 10 else 13
  body_height <- if (pooled_combined) 118 else if (pooled_types) 74 else 57
  label_height <- if (pooled_combined) 42 else if (pooled_types) 34 else 44
  legend_width <- if (pooled_window_plot) 66 else if (pooled_combined) 50 else if (pooled_types) 37 else 55
  padding_mm <- if (pooled_types) c(5, 4, 5, 4) else c(6, 7, 6, 7)
  if (pooled_window_plot) {
    legend_breaks <- c(-0.75, -0.20, 0, 0.20, 0.75)
    legend_labels <- c("-0.75", "-0.20", "0", "0.20", "0.75")
    colors <- circlize::colorRamp2(
      legend_breaks, c("#0000FF", "#9999FF", "#FFFFFF", "#FF9999", "#FF0000")
    )
  } else {
    legend_breaks <- c(-0.2, 0, 0.2)
    legend_labels <- c("-0.2", "0", "0.2")
    colors <- circlize::colorRamp2(
      legacy_breaks, colorRampPalette(c("blue", "white", "red"))(100L)
    )
  }
  heatmap <- ComplexHeatmap::Heatmap(
    plot_matrix, name = "log2(18mo / 8wk)", col = colors, na_col = "#D4D4D4",
    cluster_rows = FALSE, cluster_columns = FALSE, cluster_column_slices = FALSE,
    column_split = region_split, column_gap = grid::unit(3.5, "mm"),
    column_title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
    column_labels = plot_groups$cell_type, column_names_rot = 90,
    column_names_gp = grid::gpar(fontsize = cell_font),
    column_names_max_height = grid::unit(label_height, "mm"),
    row_names_side = "left", row_names_gp = grid::gpar(fontsize = pair_font, fontface = "bold"),
    height = grid::unit(body_height, "mm"), rect_gp = grid::gpar(col = "#333333", lwd = 0.7),
    heatmap_legend_param = list(
      title_position = "topcenter", direction = "horizontal",
      legend_width = grid::unit(legend_width, "mm"), at = legend_breaks,
      labels = legend_labels
    )
  )
  ComplexHeatmap::draw(
    heatmap, column_title = gsub("\u2013", "-", title, fixed = TRUE),
    column_title_gp = grid::gpar(fontsize = title_font, fontface = "bold"),
    heatmap_legend_side = "bottom", padding = grid::unit(padding_mm, "mm")
  )
}

draw_heatmap <- function(path, format) {
  width <- if (pooled_combined) 6 else if (pooled_types) 4 else if (all_groups) max(10, 4 + 0.34 * n_groups) else 5.5
  height <- if (pooled_combined) 9 else if (pooled_types) 6 else if (all_groups) 6.2 else 5.2
  if (format == "png") {
    png(path, width = width, height = height, units = "in", res = 300, type = "cairo", bg = "white")
  } else {
    cairo_pdf(path, width = width, height = height, bg = "white")
  }
  on.exit(dev.off())
  if (multiple_groups) {
    draw_cohort_heatmap()
  } else {
    pheatmap::pheatmap(
      plot_matrix, scale = "none", cluster_rows = FALSE, cluster_cols = FALSE,
      color = colorRampPalette(c("blue", "white", "red"))(100L), breaks = legacy_breaks,
      border_color = "black", na_col = "#D4D4D4",
      legend_breaks = c(-0.2, 0, 0.2), legend_labels = c("\u22120.2", "0", "0.2"),
      cellwidth = 108, cellheight = 31, angle_col = "0",
      labels_col = paste(gsub("_", " ", plot_groups$region, fixed = TRUE), plot_groups$cell_type, sep = "\n"),
      main = title, fontsize = 12, fontsize_row = 12, fontsize_col = 11
    )
  }
  invisible(NULL)
}

pooled_plot_title <- function(values) {
  paste(c(
    "H3K9me3 cis contact proportions",
    if (pooled_window_plot) "10-40 Mb | pooled counts, 10 kb bins" else "10–40 Mb | 10 kb steps",
    "Brain regions pooled by cell type",
    if (pooled_combined) sprintf("%d cell types", ncol(values)),
    if (anyNA(values)) "Grey: unavailable effect"
  ), collapse = "\n")
}

if (pooled_plot_only) {
  effect_column <- if (pooled_window_plot) "log2_old_young" else "median_log2_old_young"
  values <- fread(
    counts_path, sep = "\t", na.strings = "NA",
    colClasses = list(
      character = c("cell_type", "pair"), numeric = effect_column,
      integer = c("column_order", "distance_width_bp")
    )
  )
  required <- c("cell_type", "pair", effect_column, "column_order", "distance_width_bp")
  if (!all(required %chin% names(values)) || !nrow(values) ||
      anyNA(values[, .(cell_type, pair, column_order, distance_width_bp)]) ||
      any(!nzchar(values$cell_type)) ||
      !is.numeric(values[[effect_column]]) ||
      (!pooled_window_plot && any(!is.na(values[[effect_column]]) & !is.finite(values[[effect_column]]))) ||
      any(values$distance_width_bp != annotation_width) ||
      !setequal(values$pair, pairs)) {
    stop("Expected pooled heatmap values on the 10 kb distance grid", call. = FALSE)
  }
  plot_groups <- unique(values[, .(cell_type, column_order)])
  n_groups <- nrow(plot_groups)
  if ((pooled_window_plot && n_groups != 23L) ||
      anyDuplicated(plot_groups$cell_type) || !setequal(plot_groups$column_order, seq_len(n_groups)) ||
      nrow(values) != n_groups * length(pairs) || anyDuplicated(values, by = c("cell_type", "pair"))) {
    stop("Expected one effect for each cell type and pair in the saved plot order", call. = FALSE)
  }
  setorder(plot_groups, column_order)
  plot_matrix <- matrix(NA_real_, length(pairs), n_groups,
                        dimnames = list(pairs, plot_groups$cell_type))
  plot_matrix[cbind(match(values$pair, pairs), values$column_order)] <- values[[effect_column]]
  if (pooled_window_plot) {
    plot_matrix[!is.finite(plot_matrix)] <- NA_real_
  }
  title <- pooled_plot_title(plot_matrix)
  figure_dir <- file.path(output_root, "summary")
  dir.create(figure_dir, showWarnings = FALSE)
  figure_paths <- file.path(
    figure_dir,
    paste0(pooled_figure_base, ".", c("png", "pdf"))
  )
  if (any(file.exists(figure_paths))) {
    stop("The staging output already contains one or more requested figures", call. = FALSE)
  }
  draw_heatmap(figure_paths[1L], "png")
  draw_heatmap(figure_paths[2L], "pdf")
  cat(sprintf("Redrew %d x %d pooled heatmap from saved values\n", nrow(plot_matrix), ncol(plot_matrix)))
  quit(save = "no", status = 0L)
}

columns <- c("region", "cell_type", "age", "pool", "n_cells", "distance_bp", "pair", "count")
counts <- fread(
  counts_path, sep = "\t", header = TRUE, na.strings = "NA",
  colClasses = list(
    character = c("region", "cell_type", "age", "pool", "pair"),
    numeric = c("n_cells", "distance_bp", "count")
  )
)
if (!identical(names(counts), columns) || !nrow(counts) || anyNA(counts)) {
  stop("Count input must contain the eight expected fields with no missing values", call. = FALSE)
}
n_groups <- uniqueN(counts, by = group_cols)
if (!multiple_groups && n_groups != 1L) {
  stop("Use auto mode for multiple brain-region and cell-type groups", call. = FALSE)
}
if (pooled_types && (!all(counts$region == "All_brain_regions") || !all(counts$pool == "pooled"))) {
  stop("Pooled mode requires all-brain-region counts for each cell type and age", call. = FALSE)
}
if (any(!nzchar(counts$region) | !nzchar(counts$cell_type) | !nzchar(counts$pool))) {
  stop("Missing region, cell type or pool identifier in count input", call. = FALSE)
}
if (!setequal(counts$age, ages) || !setequal(counts$pair, pairs) ||
    any(!is.finite(counts$n_cells) | counts$n_cells < 1 | counts$n_cells != floor(counts$n_cells)) ||
    any(!is.finite(counts$count) | counts$count < 0 | counts$count != floor(counts$count))) {
  stop("Invalid age, contact pair, cell count or contact count in count input", call. = FALSE)
}
if (any(!is.finite(counts$distance_bp) | counts$distance_bp < min_distance |
        counts$distance_bp > max_distance | counts$distance_bp %% annotation_width != 0L)) {
  stop("Count input has distances outside the 10 kb grid from 10 to 40 Mb", call. = FALSE)
}

pool_keys <- c(group_cols, "age", "pool")
pool_sizes <- unique(counts[, c(pool_keys, "n_cells"), with = FALSE])
n_pools <- pool_sizes[, .N, by = c(group_cols, "age")]
pool_counts <- dcast(n_pools, region + cell_type ~ age, value.var = "N", fill = 0L)
setnames(pool_counts, ages, c("young_pools", "old_pools"))
if (anyDuplicated(pool_sizes, by = pool_keys)) {
  stop("Each count group must have one cell count", call. = FALSE)
}
if (pooled_types) {
  if (any(pool_counts$young_pools != 1L | pool_counts$old_pools != 1L)) {
    stop("Each cell type must have one pooled contact table at each age", call. = FALSE)
  }
} else if (any(pool_counts$young_pools < 2L | pool_counts$old_pools < 2L)) {
  stop("Both ages in every group must have at least two independent pools", call. = FALSE)
}
exact_layers <- (max_distance - min_distance) %/% annotation_width + 1L
if (nrow(counts) != nrow(pool_sizes) * exact_layers * length(pairs) ||
    anyDuplicated(counts, by = c(pool_keys, "distance_bp", "pair"))) {
  stop("Count input must have one row per pool, 10 kb distance and contact pair", call. = FALSE)
}

add_proportions <- function(d) {
  distance_keys <- c(pool_keys, "distance_start_bp")
  d[, total_contacts := sum(count), by = distance_keys]
  d[, proportion := fifelse(total_contacts > 0, count / total_contacts, NA_real_)]
  d[, passes_pool_coverage := total_contacts >= min_pool_contacts]
  sums <- d[total_contacts > 0, .(share_sum = sum(proportion)), by = distance_keys]
  if (any(abs(sums$share_sum - 1) > 1e-12)) {
    stop("The six contact proportions must sum to one wherever the denominator is positive", call. = FALSE)
  }
  d
}

exact <- counts[, .(
  region, cell_type, age, pool, n_cells, distance_width_bp = annotation_width,
  distance_start_bp = distance_bp, distance_end_bp = distance_bp, pair, count
)]
exact <- add_proportions(exact)
if (all_groups) {
  exact_coverage <- exact[, .(covered = all(passes_pool_coverage)),
                          by = c(group_cols, "distance_start_bp")]
  exact_coverage <- exact_coverage[, .(covered_layers = sum(covered)), by = group_cols]
  n_exact_eligible <- sum(exact_coverage$covered_layers >= ceiling(exact_layers * min_distance_fraction))
  if (n_exact_eligible < ceiling(n_groups * min_group_fraction)) {
    distance_width <- 1000000L
  }
  cat(sprintf(
    "10 kb coverage gate: %d/%d groups pass. Selected distance width for all groups: %d bp\n",
    n_exact_eligible, n_groups, distance_width
  ))
}
analysis_counts <- exact
if (distance_width > annotation_width) {
  # The final window includes the exact 40 Mb distance.
  last_start <- max_distance - distance_width
  counts[, distance_start_bp := pmin(
    min_distance + ((distance_bp - min_distance) %/% distance_width) * distance_width,
    last_start
  )]
  analysis_counts <- counts[, .(count = sum(count)),
    by = .(region, cell_type, age, pool, n_cells, distance_start_bp, pair)]
  analysis_counts[, distance_end_bp := distance_start_bp + distance_width]
  analysis_counts[, distance_width_bp := distance_width]
  before_binning <- exact[, .(total = sum(count)), by = pool_keys]
  after_binning <- analysis_counts[, .(total = sum(count)), by = pool_keys]
  setorderv(before_binning, pool_keys)
  setorderv(after_binning, pool_keys)
  if (!identical(before_binning, after_binning)) {
    stop("Binning changed one or more pool contact totals", call. = FALSE)
  }
  analysis_counts <- add_proportions(analysis_counts)
}

n_layers <- uniqueN(analysis_counts$distance_start_bp)
expected_layers <- if (distance_width == annotation_width) exact_layers else 30L
if (n_layers != expected_layers) {
  stop("Unexpected number of selected distance layers", call. = FALSE)
}

age_stats <- analysis_counts[, .(
  mean_proportion = mean(proportion),
  min_pool_total = min(total_contacts)
), by = c(group_cols, "distance_start_bp", "distance_end_bp", "pair", "age")]
effects <- dcast(
  age_stats, region + cell_type + distance_start_bp + distance_end_bp + pair ~ age,
  value.var = c("mean_proportion", "min_pool_total")
)
setnames(
  effects,
  c("mean_proportion_8wk", "mean_proportion_18mo", "min_pool_total_8wk", "min_pool_total_18mo"),
  c("young_mean_proportion", "old_mean_proportion", "young_min_pool_contacts", "old_min_pool_contacts")
)
effects[, common_coverage :=
  young_min_pool_contacts >= min_pool_contacts & old_min_pool_contacts >= min_pool_contacts]
effects[, status := fcase(
  !common_coverage, "low_coverage",
  young_mean_proportion == 0 & old_mean_proportion == 0, "both_ages_zero",
  young_mean_proportion == 0, "young_zero",
  old_mean_proportion == 0, "old_zero",
  default = "finite"
)]
effects[, log2_old_young := NA_real_]
effects[common_coverage & status != "both_ages_zero",
  log2_old_young := log2(old_mean_proportion / young_mean_proportion)]
effects[, distance_width_bp := distance_width]
effects[, pair_order := match(pair, pairs)]
setorder(effects, region, cell_type, distance_start_bp, pair_order)
effects[, pair_order := NULL]

min_defined_layers <- ceiling(min_distance_fraction * n_layers)
heatmap_values <- effects[, {
  defined_ratios <- log2_old_young[!is.na(log2_old_young)]
  candidate <- if (length(defined_ratios) >= min_defined_layers) median(defined_ratios) else NA_real_
  cell_status <- if (length(defined_ratios) < min_defined_layers) {
    "insufficient_defined_layers"
  } else if (!is.finite(candidate)) {
    "nonfinite_median"
  } else {
    "finite"
  }
  .(
    median_log2_old_young = if (is.finite(candidate)) candidate else NA_real_,
    distance_layers = .N,
    common_covered_layers = sum(common_coverage),
    defined_layers = length(defined_ratios),
    finite_layers = sum(is.finite(defined_ratios)),
    young_zero_layers = sum(status == "young_zero"),
    old_zero_layers = sum(status == "old_zero"),
    both_ages_zero_layers = sum(status == "both_ages_zero"),
    status = cell_status
  )
}, by = c(group_cols, "pair")]
heatmap_values[pool_counts, on = group_cols, `:=`(
  young_pools = i.young_pools, old_pools = i.old_pools
)]
heatmap_values[, `:=`(
  distance_width_bp = distance_width, min_pool_contacts = min_pool_contacts,
  min_defined_layers = min_defined_layers
)]
if (nrow(heatmap_values) != n_groups * length(pairs) ||
    anyDuplicated(heatmap_values, by = c(group_cols, "pair"))) {
  stop("The heatmap must contain one value per group and each of the six expected pairs", call. = FALSE)
}

plot_groups <- unique(heatmap_values[, ..group_cols])
setorder(plot_groups, region, cell_type)
plot_groups[, column_key := seq_len(.N)]
heatmap_values[plot_groups, on = group_cols, column_key := i.column_key]
plot_matrix <- matrix(
  NA_real_, nrow = length(pairs), ncol = n_groups,
  dimnames = list(pairs, paste(plot_groups$region, plot_groups$cell_type, sep = " / "))
)
plot_matrix[cbind(match(heatmap_values$pair, pairs), heatmap_values$column_key)] <-
  heatmap_values$median_log2_old_young

# Cluster complete columns within each region. Append incomplete columns in label order.
columns_by_region <- split(plot_groups$column_key, plot_groups$region)
column_order <- unlist(lapply(columns_by_region, function(column_keys) {
  complete <- column_keys[colSums(is.finite(plot_matrix[, column_keys, drop = FALSE])) == length(pairs)]
  if (length(complete) > 1L) {
    distances <- dist(t(plot_matrix[, complete, drop = FALSE]), method = "euclidean")
    complete <- complete[hclust(distances, method = "complete")$order]
  }
  c(complete, setdiff(column_keys, complete))
}), use.names = FALSE)
plot_groups <- plot_groups[column_order]
plot_matrix <- plot_matrix[, column_order, drop = FALSE]
heatmap_values[, `:=`(column_order = match(column_key, column_order), pair_order = match(pair, pairs))]
setorder(heatmap_values, column_order, pair_order)
heatmap_values[, c("column_key", "pair_order") := NULL]
if (!multiple_groups) {
  heatmap_values[, column_order := NULL]
}

replicate_counts <- exact
if (distance_width > annotation_width) {
  replicate_counts <- rbindlist(list(exact, analysis_counts), use.names = TRUE)
}
replicate_counts[, `:=`(age_order = match(age, ages), pair_order = match(pair, pairs))]
setorder(replicate_counts, region, cell_type, distance_width_bp, age_order, pool, distance_start_bp, pair_order)
replicate_counts[, c("age_order", "pair_order") := NULL]
setcolorder(replicate_counts, c(
  "region", "cell_type", "age", "pool", "n_cells", "distance_width_bp",
  "distance_start_bp", "distance_end_bp", "pair", "count", "total_contacts",
  "proportion", "passes_pool_coverage"
))
setcolorder(effects, c(
  "region", "cell_type", "distance_width_bp", "distance_start_bp", "distance_end_bp", "pair",
  "young_mean_proportion", "old_mean_proportion", "young_min_pool_contacts",
  "old_min_pool_contacts", "common_coverage", "log2_old_young", "status"
))
setcolorder(heatmap_values, c(
  "region", "cell_type", "pair", "median_log2_old_young", "distance_width_bp",
  "young_pools", "old_pools", "min_pool_contacts", "min_defined_layers", "distance_layers",
  "common_covered_layers", "defined_layers", "finite_layers", "young_zero_layers",
  "old_zero_layers", "both_ages_zero_layers", "status",
  if (multiple_groups) "column_order"
))
if (pooled_types) {
  replicate_counts[, c("region", "pool") := NULL]
  setnames(replicate_counts, "passes_pool_coverage", "passes_age_coverage")
  effects[, region := NULL]
  setnames(
    effects,
    c("young_mean_proportion", "old_mean_proportion", "young_min_pool_contacts", "old_min_pool_contacts"),
    c("young_proportion", "old_proportion", "young_contacts", "old_contacts")
  )
  age_sizes <- dcast(pool_sizes, region + cell_type ~ age, value.var = "n_cells")
  setnames(age_sizes, ages, c("young_nuclei", "old_nuclei"))
  heatmap_values[age_sizes, on = group_cols, `:=`(
    young_nuclei = i.young_nuclei, old_nuclei = i.old_nuclei
  )]
  heatmap_values[, c("region", "young_pools", "old_pools") := NULL]
  setnames(heatmap_values, "min_pool_contacts", "min_age_contacts")
  setcolorder(heatmap_values, c(
    "cell_type", "pair", "median_log2_old_young", "distance_width_bp", "young_nuclei", "old_nuclei"
  ))
}

table_dir <- file.path(output_root, "tables")
figure_dir <- file.path(output_root, "summary")
dir.create(table_dir, showWarnings = FALSE)
dir.create(figure_dir, showWarnings = FALSE)
table_names <- c("replicate_distance_counts.tsv", "age_distance_effects.tsv", "heatmap_values.tsv")
figure_base <- "H3K9me3_C1_C2_cis_aging_heatmap"
if (all_groups) {
  table_names <- paste0("brain_region_cell_type_", table_names)
  figure_base <- paste0(figure_base, "_cell_types")
} else if (pooled_types) {
  table_names <- paste0(pooled_table_prefix, c(
    "distance_counts.tsv", "age_distance_effects.tsv", "heatmap_values.tsv"
  ))
  figure_base <- pooled_figure_base
}
table_paths <- file.path(table_dir, table_names)
figure_paths <- file.path(figure_dir, paste0(figure_base, ".", c("png", "pdf")))
if (any(file.exists(c(table_paths, figure_paths)))) {
  stop("The staging output already contains one or more requested deliverables", call. = FALSE)
}

plot_step <- if (distance_width == annotation_width) "10 kb steps" else "1 Mb windows"
title <- paste0(
  "H3K9me3\n10\u201340 Mb cis contact proportions\n", plot_step, " | log2(18mo / 8wk)\n"
)
if (all_groups) {
  title <- paste0(
    title, n_groups, " region / cell type combinations",
    if (anyNA(plot_matrix)) " | Grey: unavailable effect"
  )
} else if (pooled_types) {
  title <- pooled_plot_title(plot_matrix)
} else {
  title <- paste0(title, pool_counts$old_pools, " old pools | ", pool_counts$young_pools, " young pools")
}

fwrite(replicate_counts, table_paths[1L], sep = "\t", na = "NA")
fwrite(effects, table_paths[2L], sep = "\t", na = "NA")
fwrite(heatmap_values, table_paths[3L], sep = "\t", na = "NA")
draw_heatmap(figure_paths[1L], "png")
draw_heatmap(figure_paths[2L], "pdf")
if (any(is.na(file.info(c(table_paths, figure_paths))$size)) ||
    any(file.info(c(table_paths, figure_paths))$size == 0)) {
  stop("An expected table or figure is missing or empty", call. = FALSE)
}

if (all_groups) {
  coverage <- unique(heatmap_values[, .(region, cell_type, common_covered_layers)])
  cat(sprintf(
    "%d regions, %d cell types, %d combinations, %s contacts, %d unavailable heatmap cells\n",
    uniqueN(plot_groups$region), uniqueN(plot_groups$cell_type), n_groups,
    format(sum(exact$count), scientific = FALSE, trim = TRUE), sum(is.na(plot_matrix))
  ))
  cat("Groups below the selected shared coverage gate:\n")
  print(coverage[common_covered_layers < min_defined_layers])
} else if (pooled_types) {
  coverage <- unique(heatmap_values[, .(cell_type, common_covered_layers)])
  cat(sprintf(
    "%d cell types, %s pooled contacts, %d unavailable heatmap cells\n",
    n_groups, format(sum(exact$count), scientific = FALSE, trim = TRUE), sum(is.na(plot_matrix))
  ))
  print(coverage[common_covered_layers < min_defined_layers])
} else {
  cat(sprintf(
    "%s / %s: %d young pools, %d old pools, %s contacts, %d of %d common distance layers\n",
    plot_groups$region, plot_groups$cell_type, pool_counts$young_pools, pool_counts$old_pools,
    format(sum(exact$count), scientific = FALSE, trim = TRUE),
    sum(effects[pair == pairs[1L], common_coverage]), n_layers
  ))
}
cat(sprintf(
  "Verified %d %s rows, %d age-distance rows, and a %d x %d heatmap\n",
  nrow(replicate_counts), if (pooled_types) "pooled count" else "replicate",
  nrow(effects), nrow(plot_matrix), ncol(plot_matrix)
))
if (multiple_groups) {
  print(heatmap_values[, .N, by = .(pair, status)][order(match(pair, pairs), status)])
} else {
  print(heatmap_values[, .(
    pair, median_log2_old_young, common_covered_layers, defined_layers, finite_layers, status
  )])
}
