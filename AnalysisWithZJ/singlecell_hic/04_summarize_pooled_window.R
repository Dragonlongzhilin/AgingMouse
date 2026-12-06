#!/usr/local/bin/Rscript
# Aggregate eligible cis distance layers and calculate pooled age effects.
# Use data.table and read DISTANCE_COUNTS_TSV from the frozen cis analysis.
# Retain 10 kb layers from 10 to 40 Mb with at least 100 contacts per age.
# An age effect needs both shared coverage and defined contacts over at least 80% of the layers.
# Write pooled cis counts and age effects to the tables/ subdirectory of STAGING_OUTPUT_ROOT.

suppressPackageStartupMessages(library(data.table))

# ---- Inputs and frozen analysis settings ----

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !file.exists(args[1L]) || !dir.exists(args[2L])) {
  stop("Usage: 04_summarize_pooled_window.R DISTANCE_COUNTS_TSV STAGING_OUTPUT_ROOT",
       call. = FALSE)
}

ages <- c("8wk", "18mo")
pairs <- c("C1-C1", "C2-C2", "Other-Other", "C1-C2", "C1-Other", "C2-Other")
expected_types <- 23L
distance_width <- 10000L
min_distance <- 10000000L
max_distance <- 40000000L
min_age_contacts <- 100L
distance_points <- seq(min_distance, max_distance, by = distance_width)
min_layers <- ceiling(0.8 * length(distance_points))

age_keys <- c("cell_type", "age")
layer_keys <- c("cell_type", "distance_start_bp")
age_layer_keys <- c(age_keys, "distance_start_bp")
count_keys <- c(age_keys, "pair")
effect_keys <- c("cell_type", "pair")
required <- c(age_layer_keys, "n_cells", "distance_end_bp", "distance_width_bp",
              "pair", "count", "total_contacts", "passes_age_coverage")

# ---- Read and validate the distance-layer grid ----

counts <- fread(
  args[1L], sep = "\t", na.strings = "NA", select = required,
  colClasses = list(
    character = c("cell_type", "age", "pair"), numeric = c("count", "total_contacts"),
    integer = c("n_cells", "distance_width_bp"), logical = "passes_age_coverage"
  )
)
if (!all(required %in% names(counts)) ||
    nrow(counts) != expected_types * length(ages) * length(distance_points) * length(pairs) ||
    anyNA(counts) || any(!nzchar(counts$cell_type)) || uniqueN(counts$cell_type) != expected_types ||
    !setequal(counts$age, ages) || !setequal(counts$pair, pairs) ||
    !setequal(counts$distance_start_bp, distance_points) ||
    any(counts$distance_start_bp != counts$distance_end_bp) ||
    any(counts$distance_width_bp != distance_width) ||
    anyDuplicated(counts, by = c(age_layer_keys, "pair"))) {
  stop("Expected complete 23-type, two-age, six-pair counts on the 10-40 Mb, 10 kb grid",
       call. = FALSE)
}
for (field in c("count", "total_contacts", "n_cells")) {
  values <- counts[[field]]
  if (!is.numeric(values) || any(!is.finite(values) | values < 0 |
                                 values >= 2^53 | values != floor(values))) {
    stop("Invalid exact nonnegative integer field: ", field, call. = FALSE)
  }
}
cohorts <- unique(counts[, .(cell_type, age, n_cells)])
if (any(cohorts$n_cells < 1L) || anyDuplicated(cohorts, by = age_keys)) {
  stop("Expected one positive nucleus count per cell type and age", call. = FALSE)
}

layer_totals <- counts[, .(
  layer_total = sum(count),
  declared_total = first(total_contacts),
  matching_totals = all(total_contacts == first(total_contacts)),
  matching_coverage = all(passes_age_coverage == (first(total_contacts) >= min_age_contacts))
), by = age_layer_keys]
if (any(!layer_totals$matching_totals | !layer_totals$matching_coverage |
        layer_totals$layer_total != layer_totals$declared_total)) {
  stop("Input totals or age coverage flags disagree with six-pair sums", call. = FALSE)
}
# ---- Pool shared covered layers and calculate age effects ----

common <- layer_totals[, .(covered = all(layer_total >= min_age_contacts)), by = layer_keys]
coverage <- common[, .(common_covered_layers = sum(covered)), by = cell_type]
covered_layers <- common[covered == TRUE, ..layer_keys]
retained <- counts[covered_layers, on = layer_keys, nomatch = 0L]

summed <- retained[, .(cis_count = sum(count)), by = count_keys]
window_counts <- unique(counts[, .(cell_type, age, n_cells, pair)])
window_counts[, cis_count := 0]
window_counts[summed, on = count_keys, cis_count := i.cis_count]
window_counts[, total_cis_count := sum(cis_count), by = age_keys]

# Sum the independent per-layer totals once per age and distance, alongside the six-pair sum.
covered_totals <- layer_totals[covered_layers, on = layer_keys, nomatch = 0L][
  , .(expected_total = sum(layer_total)), by = age_keys]
total_check <- unique(window_counts[, .(cell_type, age, total_cis_count)])
total_check[, expected_total := 0]
total_check[covered_totals, on = age_keys, expected_total := i.expected_total]
if (any(total_check$total_cis_count != total_check$expected_total) ||
    any(total_check$total_cis_count >= 2^53)) {
  stop("Six-pair window counts fail to conserve the independently summed layer totals",
       call. = FALSE)
}
window_counts[, proportion := NA_real_]
window_counts[total_cis_count > 0, proportion := cis_count / total_cis_count]
proportion_check <- window_counts[total_cis_count > 0, .(proportion_sum = sum(proportion)),
                                  by = age_keys]
if (any(abs(proportion_check$proportion_sum - 1) > 1e-12)) {
  stop("Window proportions must sum to 1 in each type and age", call. = FALSE)
}
window_counts[coverage, on = "cell_type", common_covered_layers := i.common_covered_layers]
window_counts[, c("distance_width_bp", "min_distance_bp", "max_distance_bp") :=
                list(distance_width, min_distance, max_distance)]

# An age pair at a distance is defined when at least one age has contacts in that pair.
defined <- retained[count > 0, .(defined_layers = uniqueN(distance_start_bp)), by = effect_keys]
effects <- dcast(window_counts, cell_type + pair ~ age,
                 value.var = c("n_cells", "total_cis_count", "proportion"))
setnames(
  effects,
  c("n_cells_8wk", "n_cells_18mo", "total_cis_count_8wk", "total_cis_count_18mo",
    "proportion_8wk", "proportion_18mo"),
  c("young_nuclei", "old_nuclei", "young_total_cis_count", "old_total_cis_count",
    "young_proportion", "old_proportion")
)
effects[coverage, on = "cell_type", common_covered_layers := i.common_covered_layers]
effects[, defined_layers := 0L]
effects[defined, on = effect_keys, defined_layers := i.defined_layers]
effects[, status := fcase(
  common_covered_layers < min_layers, "insufficient_common_coverage",
  young_total_cis_count == 0 | old_total_cis_count == 0, "zero_total",
  young_proportion == 0 & old_proportion == 0, "both_ages_zero",
  defined_layers < min_layers, "insufficient_defined_layers",
  young_proportion == 0, "young_zero",
  old_proportion == 0, "old_zero",
  default = "finite"
)]
effects[, log2_old_young := NA_real_]
effects[status == "finite", log2_old_young := log2(old_proportion / young_proportion)]
effects[status == "young_zero", log2_old_young := Inf]
effects[status == "old_zero", log2_old_young := -Inf]

cell_types <- sort(unique(effects$cell_type), method = "radix")
plot_values <- matrix(NA_real_, length(pairs), length(cell_types), dimnames = list(pairs, cell_types))
plot_values[cbind(match(effects$pair, pairs), match(effects$cell_type, cell_types))] <-
  effects$log2_old_young
complete <- which(colSums(is.finite(plot_values)) == length(pairs))
if (length(complete) > 1L) {
  complete <- complete[hclust(dist(t(plot_values[, complete, drop = FALSE])),
                              method = "complete")$order]
}
cell_order <- cell_types[c(complete, setdiff(seq_along(cell_types), complete))]
effects[, c("column_order", "distance_width_bp", "min_distance_bp", "max_distance_bp") :=
          list(match(cell_type, cell_order), distance_width, min_distance, max_distance)]

window_counts[, c("age_order", "pair_order") := list(match(age, ages), match(pair, pairs))]
setorder(window_counts, cell_type, age_order, pair_order)
window_counts[, c("age_order", "pair_order") := NULL]
setcolorder(window_counts, c(
  "cell_type", "age", "n_cells", "pair", "cis_count", "total_cis_count", "proportion",
  "common_covered_layers", "distance_width_bp", "min_distance_bp", "max_distance_bp"
))
effects[, pair_order := match(pair, pairs)]
setorder(effects, column_order, pair_order)
effects[, pair_order := NULL]
setcolorder(effects, c(
  "cell_type", "pair", "young_nuclei", "old_nuclei", "young_total_cis_count", "old_total_cis_count",
  "young_proportion", "old_proportion", "log2_old_young", "status", "common_covered_layers",
  "defined_layers", "column_order", "distance_width_bp", "min_distance_bp", "max_distance_bp"
))

# ---- Save the pooled counts and age effects ----

table_dir <- file.path(args[2L], "tables")
dir.create(table_dir, showWarnings = FALSE)
paths <- file.path(table_dir, c("cell_type_pooled_combined_window_counts.tsv",
                               "cell_type_pooled_combined_window_heatmap_values.tsv"))
if (any(file.exists(paths))) {
  stop("Staging output already contains a requested window table", call. = FALSE)
}
fwrite(window_counts, paths[1L], sep = "\t", na = "NA")
fwrite(effects, paths[2L], sep = "\t", na = "NA")
cat(sprintf("Verified %d distance-count rows, %d pooled count rows and %d cis effect rows\n",
            nrow(counts), nrow(window_counts), nrow(effects)))
cat(sprintf("Shared covered distances per cell type: %d-%d of %d; defined layers per pair: %d-%d\n",
            min(coverage$common_covered_layers), max(coverage$common_covered_layers),
            length(distance_points), min(effects$defined_layers), max(effects$defined_layers)))
print(merge(cohorts[, .(nuclei = sum(n_cells)), by = age],
            total_check[, .(cis_contacts = sum(total_cis_count)), by = age], by = "age"))
print(effects[, .N, by = status])
print(effects[status == "finite", .(
  decreased = sum(log2_old_young < 0), increased = sum(log2_old_young > 0),
  zero = sum(log2_old_young == 0), minimum = min(log2_old_young), maximum = max(log2_old_young)
), by = pair])
