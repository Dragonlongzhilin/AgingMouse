#' @description Plot ChromHMM states and C1 overlap in H3K4me1 peaks (Fig. 4h, S8f).
suppressPackageStartupMessages({
  library(data.table)
  library(grid)
  library(jsonlite)
})

#### ---- Inputs and outputs for the 10 kb PePr analysis ---- ####
project <- "/storage/zhangyanxiaoLab/suzhuojie/projects/pairedtag_27ac_4me1"
branch <- "H3K4me1/PePr_chromhmm/mapq0/scale/window10000/qvalue0.05/peak_overlap_weighted"
source_dir <- file.path(project, "logs", branch, "up_down_composition")
layout_dir <- file.path(source_dir, "figure4/hc_h_focus_balanced")
coverage_path <- "results/validation/chromhmm_state_coverage.tsv"
overlap_path <- "results/validation/figs8f_c1_overlap.tsv"
order_path <- "results/validation/fig4h_celltype_order.tsv"
compact_stem <- "results/figures/figure4/fig4h"
full_stem <- "results/figures/figureS8/figs8f"

#### ---- Read and validate frozen coverage and ordering ---- ####
compact <- fromJSON(file.path(layout_dir, "hc_h_order/validation.json"))
full <- fromJSON(file.path(layout_dir, "clean_labels/no_state_borders/validation.json"))
source <- fromJSON(file.path(source_dir, "validation.json"))
overlap_source <- fromJSON(file.path(project, "logs", branch, "validation.json"))

stopifnot(source$status == "COMPLETE", source$parameters$window == 10000,
          source$parameters$threshold == 0.05, source$parameters$fc == 1.2,
          source$parameters$mapq == 0, source$parameters$normalization == "scale")

#### ---- Rebuild both matrices from the measured bp totals ---- ####
states <- as.data.table(source$states)
states[, coverage := 100 * region_bp / sum(region_bp), by = .(celltype, direction)]
stopifnot(isTRUE(all.equal(states$coverage, states$region_percent, tolerance = 1e-12)),
          uniqueN(states$state) == 15L, uniqueN(states$celltype) == 68L)
sort_by_hch <- states[state == "E15" & direction == "Up"][order(coverage, celltype)]
stopifnot(identical(sort_by_hch$celltype, compact$chromhmm_order),
          isTRUE(all.equal(sort_by_hch$coverage, compact$sort_values$hc_h_percent, tolerance = 1e-12)))

overlap <- as.data.table(overlap_source$fisher)[, .(
  celltype, category,
  up = 100 * a_up_C1 / (a_up_C1 + b_up_outside),
  down = 100 * c_down_C1 / (c_down_C1 + d_down_outside)
)]
overlap <- overlap[match(full$chromhmm_order, celltype)]
stopifnot(identical(overlap$celltype, source$CD_percent$celltype),
          isTRUE(all.equal(overlap$up, source$CD_percent$up, tolerance = 1e-12)),
          isTRUE(all.equal(overlap$down, source$CD_percent$down, tolerance = 1e-12)),
          all(diff(overlap$up) >= 0),
          identical(compact$palette[, c("state", "label", "color")],
                    full$palette[, c("state", "label", "color")]))

palette <- compact$palette
category_colors <- unlist(compact$class_legend)
row_colors <- setNames(ifelse(overlap$category %chin% names(category_colors),
                             category_colors[overlap$category], "#FFFFFF"), overlap$celltype)

coverage_matrix <- function(direction_label, celltype_order) {
  table <- dcast(states[direction == direction_label], celltype ~ state, value.var = "coverage")
  matrix <- as.matrix(table[match(celltype_order, celltype), palette$state, with = FALSE])
  stopifnot(all(abs(rowSums(matrix) - 100) < 1e-9))
  matrix
}

#### ---- Shared grid primitives and panel drawing ---- ####
rectangle <- function(x, y, width, height, fill, border = NA) {
  grid.rect(x = x, y = y, width = width, height = height, just = c("left", "bottom"),
            gp = gpar(fill = fill, col = border, lwd = 0.5))
}

label <- function(text, x, y, size = 8, just = "center") {
  grid.text(text, x = x, y = y, just = just, gp = gpar(fontsize = size))
}

axis_ticks <- function(left, bottom, width, ticks, maximum, title = "", size = 8) {
  positions <- left + width * ticks / maximum
  grid.lines(c(left, left + width), c(bottom, bottom), gp = gpar(lwd = 0.5))
  grid.segments(positions, bottom, positions, bottom - 0.005, gp = gpar(lwd = 0.5))
  label(ticks, positions, bottom - 0.016, size)
  if (nzchar(title)) label(title, left + width / 2, bottom - 0.045, size + 1)
}

stacked_coverage <- function(direction_label, order, left, bottom, width, height, ticks, caption, panel_title = direction_label) {
  matrix <- coverage_matrix(direction_label, order)
  row_height <- height / nrow(matrix)
  row_bottom <- bottom + height - seq_len(nrow(matrix)) * row_height
  label(panel_title, left + width / 2, bottom + height + 0.021, 10)
  for (index in seq_len(nrow(matrix))) {
    ends <- cumsum(matrix[index, ])
    starts <- c(0, head(ends, -1L))
    drawn <- matrix[index, ] > 0
    rectangle(left + width * starts[drawn] / 100, row_bottom[index],
              width * matrix[index, drawn] / 100, row_height * 0.9, palette$color[drawn])
  }
  axis_ticks(left, bottom, width, ticks, 100, caption)
}

legend_states <- function(left, top, step, size) {
  y <- top - seq_len(nrow(palette)) * step
  rectangle(left, y - step * 0.26, 0.023, step * 0.55, palette$color)
  label(palette$label, left + 0.032, y, size, "left")
}

legend_categories <- function(left, y, size) {
  xs <- left + c(0, 0.27)
  rectangle(xs, y - 0.009, 0.017, 0.017, unname(category_colors))
  label(names(category_colors), xs + 0.025, y, size, "left")
}

draw_compact <- function() {
  grid.newpage()
  order <- compact$chromhmm_order
  bottom <- 0.145
  height <- 0.73
  row_height <- height / length(order)
  row_bottom <- bottom + height - seq_along(order) * row_height
  rectangle(0.047, row_bottom, 0.013, row_height * 0.9, unname(row_colors[order]))
  stacked_coverage("Up", order, 0.068, bottom, 0.29, height, c(0, 50, 100), "")
  stacked_coverage("Down", order, 0.39, bottom, 0.29, height, c(0, 50, 100), "")
  label("Coverage (%)", 0.37, 0.080, 9)
  legend_states(0.713, 0.895, 0.048, 8)
  legend_categories(0.14, 0.041, 8)
}

draw_full <- function() {
  grid.newpage()
  order <- full$chromhmm_order
  bottom <- 0.133
  height <- 0.817
  row_height <- height / length(order)
  row_bottom <- bottom + height - seq_along(order) * row_height
  labels <- full$display_labels$label[match(order, full$display_labels$celltype)]
  label(labels, 0.205, row_bottom + row_height / 2, 7, "right")
  rectangle(0.209, row_bottom, 0.011, row_height * 0.9, unname(row_colors[order]))
  stacked_coverage("Up", order, 0.228, bottom, 0.187, height, seq(0, 100, 25),
                   "ChromHMM coverage (%)", "Up peaks")
  stacked_coverage("Down", order, 0.442, bottom, 0.187, height, seq(0, 100, 25),
                   "ChromHMM coverage (%)", "Down peaks")
  for (index in 1:2) {
    left <- c(0.657, 0.811)[index]
    width <- 0.132
    ticks <- seq(0, 40, 10)
    scale <- full$cd_axis_max
    values <- overlap[[c("up", "down")[index]]]
    grid.segments(left + width * ticks / scale, bottom,
                  left + width * ticks / scale, bottom + height,
                  gp = gpar(col = "#E9E9E9", lwd = 0.5))
    rectangle(left, row_bottom, width * values / scale, row_height * 0.78,
              c("#7654A3", "#287DA8")[index])
    label(c("Up peaks", "Down peaks")[index], left + width / 2, bottom + height + 0.021, 10)
    axis_ticks(left, bottom, width, ticks, scale, "Overlap with C1 (%)")
  }
  legend_categories(0.231, 0.012, 8)
  y <- 0.011
  x <- 0.65
  for (group in unique(palette$group)) {
    subset <- palette[palette$group == group, ]
    for (index in seq_len(nrow(subset))) {
      rectangle(x, y + (index - 1L) * 0.013, 0.008, 0.008, subset$color[index])
      label(subset$label[index], x + 0.011, y + (index - 1L) * 0.013 + 0.004, 6.8, "left")
    }
    x <- x + 0.066
  }
}

save_grid <- function(draw, output, width, height) {
  cairo_pdf(paste0(output, ".pdf"), width = width, height = height, bg = "white")
  draw()
  invisible(dev.off())
  png(paste0(output, ".png"), width = width, height = height, units = "in", res = 300, type = "cairo")
  draw()
  invisible(dev.off())
}

#### ---- Export plot tables and figures ---- ####
fwrite(states, coverage_path, sep = "\t")
fwrite(overlap, overlap_path, sep = "\t")
fwrite(data.table(rank = seq_along(compact$chromhmm_order), celltype = compact$chromhmm_order),
       order_path, sep = "\t")
save_grid(draw_compact, compact_stem, 4.6, 3.3)
save_grid(draw_full, full_stem, 12.3, 13.0)
