#' @description Plot signed masking probability differences in BAT and liver (Fig. 5f, 5g).
library(ggplot2)
library(grid)

#### ---- Project paths and display settings ---- ####
project <- "/storage/zhangyanxiaoLab/suzhuojie/projects/pairedtag_code_organization"
results <- file.path(project, "results")
marks <- c("H3K36me3", "H3K27ac", "H3K4me1", "H3K4me3", "H3K27me3", "H3K9me3")
classes <- c("Stable", "Up", "Down")
class_colors <- c("#9AA0A6", "#C03A4A", "#3B6FB6")
limit <- 0.4
targets <- list(
  fig5f = list(cell = "bat_Brown_adipocytes", label = "BAT: Brown adipocytes", counts = c(1088, 1676, 1103)),
  fig5g = list(cell = "liver_Hepatocytes", label = "Liver: Hepatocytes", counts = c(691, 1172, 773))
)

#### ---- Read the verified matrix and preserve its row order ---- ####
read_matrix <- function(target) {
  path <- file.path(results, "tables/epiaging_masking", paste0(target$cell, "_probability_delta.tsv"))
  data <- read.delim(path, check.names = FALSE, colClasses = c(gene_id = "character"))
  stopifnot(
    nrow(data) == sum(target$counts), !anyDuplicated(data$gene_id),
    identical(data$row_index, seq_len(nrow(data))),
    all(tabulate(data$true_label + 1L, 3L) == target$counts),
    all(order(data$true_label, -data$full_p_true, data$gene_id, method = "radix") == seq_len(nrow(data)))
  )
  values <- as.matrix(data[paste0("delta_", marks)])
  masked <- as.matrix(data[paste0("masked_", marks)])
  stopifnot(all(is.finite(values)), max(abs(values - (data$full_p_true - masked))) < 1e-12)
  split(seq_len(nrow(data)), data$true_label) |>
    lapply(function(rows) values[rows, , drop = FALSE])
}

#### ---- Draw equal-height class blocks ---- ####
draw_heatmap <- function(target, blocks) {
  color_breaks <- seq(-limit, limit, length.out = 257)
  colors <- colorRampPalette(c("#3B6FB6", "#FFFFFF", "#C03A4A"))(256)
  colorize <- function(values) {
    clipped <- pmax(-limit, pmin(limit, values))
    index <- findInterval(clipped, color_breaks, all.inside = TRUE)
    matrix(colors[index], nrow = nrow(values), ncol = ncol(values))
  }
  grid.newpage()
  grid.text(target$label, x = 0.55, y = 0.96, gp = gpar(fontsize = 10))
  center <- 0.57
  width <- 0.73
  top <- 0.905
  height <- 0.217
  gap <- 0.011
  for (i in seq_along(blocks)) {
    y <- top - (i - 1) * (height + gap) - height / 2
    grid.raster(as.raster(colorize(blocks[[i]])), x = center, y = y, width = width, height = height, interpolate = FALSE)
    grid.rect(x = 0.188, y = y, width = 0.012, height = height, gp = gpar(fill = class_colors[i], col = NA))
    grid.text(classes[i], x = 0.141, y = y, rot = 90, gp = gpar(fontsize = 9))
  }
  for (i in seq_along(marks)) {
    x <- center - width / 2 + (i - 0.5) * width / length(marks)
    grid.text(marks[i], x = x, y = 0.219, rot = 45, just = "right", gp = gpar(fontsize = 7))
  }
  grid.raster(as.raster(matrix(colors, 1)), x = 0.55, y = 0.071, width = 0.41, height = 0.017, interpolate = TRUE)
  grid.text(c("-0.4", "0", "0.4"), x = c(0.345, 0.55, 0.755), y = 0.099, gp = gpar(fontsize = 6.5))
  grid.text(expression(Delta * P[true]), x = 0.55, y = 0.035, gp = gpar(fontsize = 7))
}

#### ---- Save the manuscript panels ---- ####
for (panel in names(targets)) {
  target <- targets[[panel]]
  blocks <- read_matrix(target)
  stem <- file.path(results, "figures/figure5", panel)
  cairo_pdf(paste0(stem, ".pdf"), width = 2.5, height = 3.65)
  draw_heatmap(target, blocks)
  dev.off()
  png(paste0(stem, ".png"), width = 2.5, height = 3.65, units = "in", res = 600, type = "cairo", bg = "white")
  draw_heatmap(target, blocks)
  dev.off()
  cat(panel, " plotted class sizes ", paste(target$counts, collapse = "/"),
      " in validated order using a symmetric +/-0.4 scale.\n", sep = "")
}
