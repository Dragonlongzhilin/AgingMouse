#!/usr/local/bin/Rscript
# Figure 4e. Plot Tbx21 and Foxo1 on their existing embeddings for m3 and m27.

library(data.table)
library(ggplot2)
library(Matrix)
library(patchwork)
library(Seurat)
setDTthreads(4L)
future::plan("sequential")
set.seed(1234)

# ---- Inputs and settings ----

source_project <- "/storage/zhangyanxiaoLab/suzhuojie/projects/pairedtag_27ac_4me1"
tbx21_path <- file.path(source_project, "result/celltype_subcluster/spleen_subcluster",
                       "pc12_cluster_markers/objects/spleen_B_cells_pc12_selected.rds")
foxo1_path <- paste0(
  "/storage/zhangyanxiaoLab/longzhilin/Projects/AgingMouse/PairedTag/1.dataPreprocessing/",
  "BAT/MergeAllAssay/subCellType/Brown_adipocytes/Brown adipocytes.rds"
)
output_stem <- "results/figures/figure4/fig4e"
table_dir <- "results/tables/rna_featureplots"
validation_path <- "results/validation/rna_featureplots.tsv"
age_labels <- c(m3 = "Young", m27 = "Old")
feature_colors <- c("#EBEBEB", "#F57C00", "#7F0000")
point_size <- 1.20
raster_size <- c(512, 512)

# ---- Read the frozen coordinates and RNA values ----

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

read_feature <- function(path, gene, reduction, validate_read_depth) {
  message("Reading ", gene, " from ", path)
  original <- readRDS(path)
  age <- as.character(original$age)
  cells <- colnames(original)
  coordinates <- original@reductions[[reduction]]@cell.embeddings

  stopifnot("RNA" %in% names(original@assays), !anyDuplicated(cells),
            all(names(age_labels) %in% age), !anyNA(age),
            identical(rownames(coordinates), cells), ncol(coordinates) == 2L,
            all(is.finite(coordinates)))
  assay <- original@assays$RNA
  if ("layers" %in% names(attributes(assay))) {
    counts <- read_layered_rna(assay, gene, cells, "counts")
    normalized <- read_layered_rna(assay, gene, cells, "data")
    stopifnot(!is.null(counts))
    expression <- if (is.null(normalized)) {
      log1p(counts$values / counts$totals * 10000)
    } else {
      normalized$values
    }
    raw <- counts$values
    totals <- counts$totals
  } else {
    raw <- as.numeric(assay@counts[gene, cells])
    expression <- as.numeric(assay@data[gene, cells])
    totals <- if (validate_read_depth) {
      as.numeric(Matrix::colSums(assay@counts[, cells, drop = FALSE]))
    } else {
      as.numeric(original$nCount_RNA)
    }
  }
  stopifnot(all(is.finite(expression) & expression >= 0),
            all(is.finite(raw) & raw >= 0), length(raw) == length(cells))
  if (validate_read_depth) {
    stopifnot(all(is.finite(totals) & totals > 0),
              max(abs(expression - log1p(raw / totals * 10000))) < 1e-5)
    if ("nCount_RNA" %in% colnames(original[[]])) {
      stopifnot(identical(as.numeric(original$nCount_RNA), as.numeric(totals)))
    }
  }
  if (gene == "Tbx21") {
    stopifnot(abs(quantile(expression[expression > 0], 0.99) - 4.1870287) < 1e-6)
  }
  data.table(cell = cells, age = age, umap_x = coordinates[, 1], umap_y = coordinates[, 2],
             raw_count = raw, normalized_expression = expression)
}

# ---- Plot the two ages in the same coordinate space ----

plot_feature <- function(data, gene, title) {
  selected <- copy(data[age %in% names(age_labels)])
  make_matrix <- function(values) {
    Matrix(matrix(values, nrow = 1, dimnames = list(gene, selected$cell)), sparse = TRUE)
  }
  plotting_object <- CreateSeuratObject(counts = make_matrix(selected$raw_count),
                                        min.cells = 0, min.features = 0)
  plotting_object <- SetAssayData(plotting_object, assay = "RNA", slot = "data",
                                  new.data = make_matrix(selected$normalized_expression))
  xy <- as.matrix(selected[, .(umap_x, umap_y)])
  rownames(xy) <- selected$cell
  colnames(xy) <- c("UMAP_1", "UMAP_2")
  plotting_object[["umap"]] <- CreateDimReducObject(embeddings = xy, key = "UMAP_", assay = "RNA")
  stopifnot(identical(Embeddings(plotting_object, "umap"), xy))

  positive <- data$normalized_expression[data$normalized_expression > 0]
  stopifnot(length(positive) > 0L)
  positive_p99 <- as.numeric(quantile(positive, 0.99))
  x_range <- range(data$umap_x)
  y_range <- range(data$umap_y)
  x_limits <- x_range + c(-0.11, 0.03) * diff(x_range)
  y_limits <- y_range + c(-0.20, 0.03) * diff(y_range)
  arrow_x <- x_range[1] - 0.07 * diff(x_range)
  arrow_y <- y_range[1] - 0.10 * diff(y_range)
  plots <- list()
  checks <- list()

  for (age_group in names(age_labels)) {
    age_cells <- selected[age == age_group, cell]
    panel <- FeaturePlot(
      plotting_object, features = gene, cells = age_cells, reduction = "umap",
      cols = feature_colors, min.cutoff = 0, max.cutoff = positive_p99,
      order = TRUE, pt.size = point_size, raster = TRUE, raster.dpi = raster_size,
      combine = FALSE
    )[[1L]]
    stopifnot(nrow(panel$data) == length(age_cells), setequal(rownames(panel$data), age_cells),
              setequal(unique(panel$data[[gene]]), 1:3))
    check_cells <- match(rownames(panel$data), selected$cell)
    stopifnot(identical(panel$data$UMAP_1, selected$umap_x[check_cells]),
              identical(panel$data$UMAP_2, selected$umap_y[check_cells]))
    selected[check_cells, display_level := panel$data[[gene]]]
    checks[[age_group]] <- data.table(
      gene = gene, age = age_group, cells = length(age_cells), positive_p99 = positive_p99,
      display_levels = paste(sort(unique(panel$data[[gene]])), collapse = ","),
      point_size = point_size, embedding_matches = TRUE
    )
    plots[[age_group]] <- panel +
      scale_color_gradientn(colours = feature_colors, limits = c(1, 3), breaks = 1:3,
                            name = "Log-normalized\nexpression") +
      # Replace the FeaturePlot scale limits so the UMAP arrows and age labels
      # remain visible in the padding around the embedded cells.
      scale_x_continuous(limits = x_limits) +
      scale_y_continuous(limits = y_limits) +
      coord_fixed(xlim = x_limits, ylim = y_limits, expand = FALSE) +
      annotate("segment", x = arrow_x, y = arrow_y, xend = arrow_x + 0.13 * diff(x_range),
               yend = arrow_y, arrow = grid::arrow(length = grid::unit(1.4, "mm")),
               linewidth = 0.35) +
      annotate("segment", x = arrow_x, y = arrow_y, xend = arrow_x,
               yend = arrow_y + 0.13 * diff(y_range),
               arrow = grid::arrow(length = grid::unit(1.4, "mm")), linewidth = 0.35) +
      annotate("text", x = arrow_x, y = arrow_y - 0.055 * diff(y_range), label = "UMAP",
               size = 2.4, hjust = 0) +
      annotate("text", x = mean(x_range), y = arrow_y - 0.055 * diff(y_range),
               label = age_labels[[age_group]], size = 3.1) +
      labs(title = NULL, x = NULL, y = NULL) +
      theme_void(base_size = 9) +
      theme(legend.key.height = grid::unit(12, "pt"),
            legend.key.width = grid::unit(7, "pt"),
            plot.margin = margin(1, 3, 1, 3))
  }
  stopifnot(!anyNA(selected$display_level))
  list(
    figure = wrap_plots(plots, nrow = 1L, guides = "collect"),
    title = title,
    points = selected,
    checks = rbindlist(checks)
  )
}

tbx21_data <- read_feature(tbx21_path, "Tbx21", "umap_harmony_pc12", validate_read_depth = FALSE)
tbx21 <- plot_feature(tbx21_data, "Tbx21", "italic(Tbx21) ~ '(Spleen: B cells)'")
invisible(gc())
foxo1_data <- read_feature(foxo1_path, "Foxo1", "umap", validate_read_depth = TRUE)
foxo1 <- plot_feature(foxo1_data, "Foxo1", "italic(Foxo1) ~ '(BAT: Brown adipocytes)'")
add_heading <- function(feature) {
  feature$figure + plot_annotation(
    title = parse(text = feature$title),
    theme = theme(plot.title = element_text(hjust = 0.5, size = 11))
  )
}
figure <- wrap_plots(wrap_elements(full = add_heading(tbx21)),
                     wrap_elements(full = add_heading(foxo1)), ncol = 1L)

# ---- Save the figure and exact plotting inputs ----

ggsave(paste0(output_stem, ".pdf"), figure, width = 6.00, height = 6.10,
       device = cairo_pdf, bg = "white")
ggsave(paste0(output_stem, ".png"), figure, width = 6.00, height = 6.10,
       dpi = 300, bg = "white")
fwrite(tbx21$points, file.path(table_dir, "tbx21_feature_data.tsv.gz"), sep = "\t")
fwrite(foxo1$points, file.path(table_dir, "foxo1_feature_data.tsv.gz"), sep = "\t")
checks <- rbindlist(list(tbx21$checks, foxo1$checks))
fwrite(checks, validation_path, sep = "\t")
print(checks)
