#!/usr/local/bin/Rscript
#' @description Plot Tbx21 and Foxo1 on existing UMAP embeddings with one continuous colour scale (Fig. 4e).

library(data.table)
library(ggplot2)
library(Matrix)
library(patchwork)
library(Seurat)
# The plot also uses the scattermore and scales namespaces.
setDTthreads(4L)

#### ---- Inputs and settings ---- ####

source_project <- "/storage/zhangyanxiaoLab/suzhuojie/projects/pairedtag_27ac_4me1"
tbx21_path <- file.path(source_project, "result/celltype_subcluster/spleen_subcluster",
                       "pc12_cluster_markers/objects/spleen_B_cells_pc12_selected.rds")
foxo1_path <- paste0(
  "/storage/zhangyanxiaoLab/longzhilin/Projects/AgingMouse/PairedTag/1.dataPreprocessing/",
  "BAT/MergeAllAssay/subCellType/Brown_adipocytes/Brown adipocytes.rds"
)
output_stem <- "results/figures/figure4/fig4e"
age_labels <- c(m3 = "Young", m27 = "Old")
feature_colors <- c("#EBEBEB", "#F57C00", "#7F0000")
expression_limits <- c(0, 4)
point_size <- 1.20
raster_size <- c(512, 512)
foxo1_x_span_multiplier <- 1.22

#### ---- Read the original coordinates and RNA expression ---- ####

read_layered_rna <- function(assay, gene, cells, prefix) {
  layers <- names(assay@layers)
  selected <- layers[grepl(paste0("^", prefix, "($|[.])"), layers)]
  if (length(selected) == 0L) return(NULL)

  gene_values <- setNames(rep(NA_real_, length(cells)), cells)
  totals <- gene_values
  feature_map <- as.matrix(assay@features)
  cell_map <- as.matrix(assay@cells)
  for (layer in selected) {
    layer_matrix <- assay@layers[[layer]]
    layer_features <- rownames(feature_map)[feature_map[, layer]]
    layer_cells <- rownames(cell_map)[cell_map[, layer]]
    stopifnot(gene %in% layer_features, all(layer_cells %in% cells),
              all(is.na(gene_values[layer_cells])),
              length(layer_features) == nrow(layer_matrix),
              length(layer_cells) == ncol(layer_matrix))
    gene_values[layer_cells] <- as.numeric(layer_matrix[match(gene, layer_features), ])
    if (prefix == "counts") totals[layer_cells] <- Matrix::colSums(layer_matrix)
  }
  stopifnot(all(is.finite(gene_values) & gene_values >= 0))
  list(values = unname(gene_values), totals = unname(totals))
}

read_feature <- function(path, gene, reduction) {
  message("Reading ", gene, " from ", path)
  object <- readRDS(path)
  age <- as.character(object$age)
  cells <- colnames(object)
  coordinates <- object@reductions[[reduction]]@cell.embeddings

  stopifnot("RNA" %in% names(object@assays), !anyDuplicated(cells),
            all(names(age_labels) %in% age), !anyNA(age),
            identical(rownames(coordinates), cells), ncol(coordinates) == 2L,
            all(is.finite(coordinates)))
  assay <- object@assays$RNA
  if ("layers" %in% names(attributes(assay))) {
    normalized <- read_layered_rna(assay, gene, cells, "data")
    if (is.null(normalized)) {
      counts <- read_layered_rna(assay, gene, cells, "counts")
      stopifnot(!is.null(counts), all(is.finite(counts$totals) & counts$totals > 0))
      expression <- log1p(counts$values / counts$totals * 10000)
    } else {
      expression <- normalized$values
    }
  } else {
    expression <- as.numeric(assay@data[gene, cells])
  }
  stopifnot(length(expression) == length(cells), all(is.finite(expression) & expression >= 0))
  data.table(age = age, umap_x = coordinates[, 1], umap_y = coordinates[, 2],
             normalized_expression = expression)
}

#### ---- Prepare the two genes ---- ####

tbx21_data <- read_feature(tbx21_path, "Tbx21", "umap_harmony_pc12")
invisible(gc())
foxo1_data <- read_feature(foxo1_path, "Foxo1", "umap")
print(rbindlist(list(
  tbx21_data[age %in% names(age_labels), .(gene = "Tbx21", cells = .N), by = age],
  foxo1_data[age %in% names(age_labels), .(gene = "Foxo1", cells = .N), by = age]
)))

#### ---- Plot the two ages in the same coordinate space ---- ####

expression_scale <- scale_color_gradientn(
  colours = feature_colors, limits = expression_limits, breaks = 1:3,
  oob = scales::squish, name = "Log-normalized\nexpression"
)

plot_feature <- function(data, x_span_multiplier = 1) {
  x_range <- range(data$umap_x)
  y_range <- range(data$umap_y)
  x_limits <- x_range + c(-0.11, 0.03) * diff(x_range)
  y_limits <- y_range + c(-0.20, 0.03) * diff(y_range)
  x_center <- mean(x_range)
  arrow_x <- x_range[1] - 0.07 * diff(x_range)
  arrow_y <- y_range[1] - 0.10 * diff(y_range)
  arrow_x_length <- 0.13 * diff(x_range)
  if (x_span_multiplier != 1) {
    x_limits <- x_center + (x_limits - x_center) * x_span_multiplier
    arrow_x <- x_center + (arrow_x - x_center) * x_span_multiplier
    arrow_x_length <- arrow_x_length * x_span_multiplier
  }
  lapply(names(age_labels), function(age_group) {
    # Draw the highest-expression cells last.
    age_data <- data[age == age_group][order(normalized_expression)]
    ggplot(age_data, aes(umap_x, umap_y, colour = normalized_expression)) +
      scattermore::geom_scattermore(pointsize = point_size, pixels = raster_size) +
      expression_scale +
      scale_x_continuous(limits = x_limits) +
      scale_y_continuous(limits = y_limits) +
      # Match the expanded x span to preserve the panel and its vertical scale.
      coord_fixed(ratio = x_span_multiplier, xlim = x_limits, ylim = y_limits, expand = FALSE) +
      annotate("segment", x = arrow_x, y = arrow_y, xend = arrow_x + arrow_x_length,
               yend = arrow_y, arrow = grid::arrow(length = grid::unit(1.4, "mm")),
               linewidth = 0.35) +
      annotate("segment", x = arrow_x, y = arrow_y, xend = arrow_x,
               yend = arrow_y + 0.13 * diff(y_range),
               arrow = grid::arrow(length = grid::unit(1.4, "mm")), linewidth = 0.35) +
      annotate("text", x = arrow_x, y = arrow_y - 0.055 * diff(y_range), label = "UMAP",
               size = 2.4, hjust = 0) +
      annotate("text", x = x_center, y = arrow_y - 0.055 * diff(y_range),
               label = age_labels[[age_group]], size = 3.1) +
      labs(title = NULL, x = NULL, y = NULL) +
      theme_void(base_size = 9) +
      theme(legend.key.height = grid::unit(12, "pt"),
            legend.key.width = grid::unit(7, "pt"),
            plot.margin = margin(1, 3, 1, 3))
  })
}

#### ---- Assemble the four UMAP panels ---- ####

panel_title <- function(title) {
  wrap_elements(full = grid::textGrob(title, gp = grid::gpar(fontsize = 11)))
}
tbx21 <- plot_feature(tbx21_data)
foxo1 <- plot_feature(foxo1_data, x_span_multiplier = foxo1_x_span_multiplier)
figure <- wrap_plots(
  A = panel_title(expression(italic(Tbx21) ~ "(Spleen: B cells)")),
  B = tbx21[[1L]], C = tbx21[[2L]],
  D = panel_title(expression(italic(Foxo1) ~ "(BAT: Brown adipocytes)")),
  E = foxo1[[1L]], F = foxo1[[2L]], G = guide_area(),
  design = "AAG\nBCG\nDDG\nEFG", widths = c(1, 1, 0.36),
  heights = c(0.10, 1, 0.10, 1), guides = "collect"
)

#### ---- Save the figure ---- ####
ggsave(paste0(output_stem, ".pdf"), figure, width = 6.00, height = 6.10,
       device = cairo_pdf, bg = "white")
ggsave(paste0(output_stem, ".png"), figure, width = 6.00, height = 6.10,
       dpi = 300, bg = "white")
