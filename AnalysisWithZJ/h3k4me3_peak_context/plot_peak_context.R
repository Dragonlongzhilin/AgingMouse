#' @description Plot the genomic distribution of age-up H3K4me3 peaks (Fig. 4f).
source("code/h3k4me3_peak_context/prepare_peak_data.R")
suppressPackageStartupMessages(library(ggplot2))

#### ---- Inputs and thresholds ---- ####
selection_path <- file.path(peak_metadata, "top100_age_cell_ratio_le3_celltypes.tsv")
reference_log <- file.path(
  peak_project, "logs", peak_task,
  "run_up_region_circular_top100_age_cell_ratio_le3_pvalue_lt0.01_log2fc_gt1_peak_count_category_sorted.log"
)
output <- "results/figures/figure4/fig4f"
counts_path <- "results/validation/fig4f_peak_counts.tsv"
sectors_path <- "results/validation/fig4f_sectors.tsv"
p_cutoff <- 0.01
fold_change_cutoff <- 1
sector_gap <- 8
inner_radius <- 0.8

#### ---- Recompute the regional peak counts ---- ####
selection <- fread(selection_path)[order(H3K4me3_depth_rank)]
palette <- read_last_log_table(reference_log, "LEGEND_ORDER")
reference <- read_last_log_table(reference_log, "COMPLETE_REGIONAL_ORDER_INCLUDING_ZERO")[, .(
  context = region, celltype = tissue_cellType, category = celltype_category, peak_n, palette_order
)]
# Use the source palette order for every sector and for the legend.
category_palette <- unique(reference[, .(category, palette_order)])[order(palette_order)]
category_levels <- category_palette$category
stopifnot(!anyDuplicated(category_levels), !anyDuplicated(category_palette$palette_order),
          setequal(category_levels, palette$category))
colors <- setNames(palette$color, palette$category)[category_levels]
stopifnot(
  nrow(selection) == 90L, all(selection$Young_cell_count <= 3 * selection$Old_cell_count),
  all(selection$Old_cell_count <= 3 * selection$Young_cell_count),
  all(selection$Young_cell_count + selection$Old_cell_count > 0)
)

peaks <- prepare_up_peaks(selection$tissue_cellType, p_cutoff, fold_change_cutoff)
regional_counts <- peaks[, .(peak_n = .N), by = .(celltype, context)]
bars <- merge(
  CJ(celltype = selection$tissue_cellType, context = genomic_context_levels),
  regional_counts, by = c("celltype", "context"), all.x = TRUE
)
bars[is.na(peak_n), peak_n := 0L]
bars <- merge(
  bars, selection[, .(celltype = tissue_cellType, category = celltype_category, H3K4me3_depth_rank)],
  by = "celltype"
)
key_columns <- c("context", "celltype")
count_columns <- c(key_columns, "category", "peak_n")
stopifnot(!anyDuplicated(bars, by = key_columns), !anyDuplicated(reference, by = key_columns),
          identical(bars[, ..count_columns][order(context, celltype)],
                    reference[, ..count_columns][order(context, celltype)]))

category_means <- bars[, .(mean_peak_n = mean(peak_n)), by = .(context, category)]
category_means <- merge(category_means, category_palette, by = "category")
category_means[, category_order := match(category, category_levels)]
bars <- merge(bars, category_means, by = c("context", "category"))
setorder(bars, context, category_order, -peak_n, H3K4me3_depth_rank)
stopifnot(nrow(bars) == nrow(reference),
          bars[, all(vapply(split(category, context), function(x) {
            identical(unique(x), category_levels)
          }, logical(1)))])

#### ---- Lay out the three sectors and count-proportional bars ---- ####
sectors <- bars[, .(peak_n = sum(peak_n)), by = context]
sectors <- sectors[match(genomic_context_levels, context)]
sectors[, percentage := 100 * peak_n / sum(peak_n)]
reference_sectors <- read_last_log_table(reference_log, "POOLED_ARCS")
stopifnot(identical(sectors$peak_n, reference_sectors$peak_n),
          isTRUE(all.equal(sectors$percentage, reference_sectors$pooled_pct, tolerance = 1e-12)),
          identical(round(sectors$percentage, 1), c(42.6, 34.7, 22.7)))

sectors[, span := (360 - .N * sector_gap) * percentage / 100]
sectors[, start := c(0, head(cumsum(span + sector_gap), -1L))]
sectors[, start := start + 270 - (start[1L] + span[1L] / 2)]
sectors[, end := start + span]
sectors[, angle := (start + end) / 2]
stopifnot(isTRUE(all.equal(sectors$start, reference_sectors$start_deg, tolerance = 1e-12)))

visible <- merge(bars[peak_n > 0], sectors[, .(context, start, span)], by = "context")
setorder(visible, context, category_order, -peak_n, H3K4me3_depth_rank)
visible[, slot := span / .N, by = context]
visible[, bar_start := start + (seq_len(.N) - 0.925) * slot, by = context]
visible[, bar_end := bar_start + 0.85 * slot]
guide_counts <- pretty(c(0, max(visible$peak_n)), n = 3)
guide_counts <- guide_counts[guide_counts > 0]
count_scale <- 1.25 / max(guide_counts)

polar_xy <- function(angle, radius) {
  radians <- (90 - angle) * pi / 180
  data.table(x = radius * cos(radians), y = radius * sin(radians))
}

polygons <- rbindlist(lapply(seq_len(nrow(visible)), function(index) {
  bar <- visible[index]
  angle <- seq(bar$bar_start, bar$bar_end, length.out = 8)
  polygon <- polar_xy(c(angle, rev(angle)),
                      rep(c(inner_radius, inner_radius + bar$peak_n * count_scale), each = 8))
  polygon[, c("bar", "category") := list(index, bar$category)]
  polygon
}))

arcs <- function(offsets) {
  rbindlist(lapply(seq_len(nrow(sectors)), function(index) {
    angle <- seq(sectors$start[index], sectors$end[index], length.out = 160)
    rbindlist(lapply(offsets, function(radius) {
      arc <- polar_xy(angle, radius)
      arc[, id := paste(index, radius)]
      arc
    }))
  }))
}

guides <- arcs(inner_radius + count_scale * guide_counts)
inner <- arcs(inner_radius - 0.09)
outside_labels <- cbind(sectors, polar_xy(sectors$angle, 2.2))
inside_labels <- cbind(sectors, polar_xy(sectors$angle, 0.52))
outside_labels[, text_angle := (90 - angle) %% 180 - 90]
outside_labels[context == "TSS", text_angle := 90]
inside_labels[, text_angle := outside_labels$text_angle]
guide_labels <- polar_xy(rep(tail(sectors$end, 1L) + sector_gap / 2, length(guide_counts)),
                         inner_radius + count_scale * guide_counts)
guide_labels[, label := format(guide_counts, big.mark = ",", trim = TRUE)]

#### ---- Draw the genomic context plot ---- ####
figure <- ggplot() +
  geom_path(data = guides, aes(x, y, group = id), color = "#E6E8EB", linewidth = 0.35) +
  geom_polygon(data = polygons, aes(x, y, group = bar, fill = category),
               color = "white", linewidth = 0.08) +
  geom_path(data = inner, aes(x, y, group = id), color = "#414141", linewidth = 0.55) +
  geom_text(data = outside_labels, aes(x, y, label = context, angle = text_angle), size = 3.5) +
  geom_text(data = inside_labels, aes(x, y, label = sprintf("%.1f%%", percentage), angle = text_angle), size = 3.3) +
  geom_text(data = guide_labels, aes(x, y, label = label), hjust = 0.35, size = 2.5) +
  annotate("text", x = 0, y = 0, label = "Up peaks", size = 3.6) +
  scale_fill_manual(values = colors, breaks = category_levels) +
  coord_equal(xlim = c(-2.5, 2.5), ylim = c(-2.5, 2.5), expand = FALSE) +
  labs(title = "H3K4me3", fill = NULL) +
  guides(fill = guide_legend(ncol = 3, byrow = FALSE)) +
  theme_void(base_size = 11) +
  theme(legend.position = "bottom", plot.title = element_text(hjust = 0.5),
        legend.key.size = grid::unit(2.6, "mm"), legend.text = element_text(size = 8))

#### ---- Save the regional counts and figure ---- ####
fwrite(bars, counts_path, sep = "\t")
fwrite(sectors, sectors_path, sep = "\t")
ggsave(paste0(output, ".pdf"), figure, width = 5.2, height = 5.2, device = cairo_pdf, bg = "white")
ggsave(paste0(output, ".png"), figure, width = 5.2, height = 5.2, dpi = 300, bg = "white")
