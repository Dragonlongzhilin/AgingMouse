#' @description Plot Top30 independent-test Precision and Recall (Fig. 5c, S9a, S9b).
library(ggplot2)
library(jsonlite)

#### ---- Dependencies and paths ---- ####
project <- "/storage/zhangyanxiaoLab/suzhuojie/projects"
top30 <- file.path(project, "pairtag_model/output/EpiAging_AT_v5/Top30_results")
source_dir <- file.path(top30, "summary/performance")
scores_path <- file.path(source_dir, "tables/metrics_by_celltype.tsv")
source_plot_path <- file.path(source_dir, "source/plot_source.json")
celltypes_path <- file.path(top30, "celltype_index.tsv")
output <- "results"
main_figure_stem <- "figures/figure5/fig5c"
heatmap_stem <- "figures/figureS9/figs9a"
supplement_figure_stem <- "figures/figureS9/figs9b"
validation_file <- "validation/epiaging_performance.json"
methods <- c("full", "rf_full", "single/H3K36me3", "single/H3K4me3", "single/H3K27me3")
model_labels <- c("Full model", "Random\nForest", "H3K36me3", "H3K4me3", "H3K27me3")
metrics <- c("all_precision", "all_recall", "deg_precision", "deg_recall")
metric_labels <- c("Precision", "Recall", "DEG Precision", "DEG Recall")
palette <- setNames(c("#C7D9E8", rep("#E4E4E4", 4)), model_labels)

#### ---- Read and verify the original plot values ---- ####
score_table <- read.delim(scores_path)
source_plot <- fromJSON(source_plot_path)
celltypes <- read.delim(celltypes_path)
celltypes <- celltypes[order(celltypes$rank), ]
key <- paste(score_table$celltype, score_table$method)
source_rows <- match(key, paste(source_plot$celltype_metrics$celltype, source_plot$celltype_metrics$method))
stopifnot(
  nrow(score_table) == 150L, !anyDuplicated(key), !anyNA(source_rows),
  identical(as.integer(celltypes$rank), 1:30), !anyDuplicated(celltypes$celltype),
  setequal(score_table$celltype, celltypes$celltype), setequal(score_table$method, methods),
  all(table(score_table$celltype) == 5L), all(table(score_table$method) == 30L),
  all(is.finite(as.matrix(score_table[metrics]))),
  min(as.matrix(score_table[metrics])) >= 0, max(as.matrix(score_table[metrics])) <= 1
)
snapshot_error <- max(abs(as.matrix(score_table[metrics]) -
                         as.matrix(source_plot$celltype_metrics[source_rows, metrics])))
stopifnot(snapshot_error < 1e-12)

plot_values <- do.call(rbind, lapply(seq_along(metrics), function(i) {
  data.frame(
    celltype = score_table$celltype,
    model = factor(model_labels[match(score_table$method, methods)], levels = model_labels),
    metric = factor(metric_labels[i], levels = metric_labels),
    score = score_table[[metrics[i]]],
    percent = 100 * score_table[[metrics[i]]]
  )
}))

#### ---- Plot the all-gene and DEG summaries ---- ####
plot_violins <- function(selected, y_label, show_reference = FALSE) {
  values <- plot_values[plot_values$metric %in% selected, ]
  plot <- ggplot(values, aes(model, percent))
  if (show_reference) {
    plot <- plot +
      geom_hline(yintercept = 33, color = "#D62728", linewidth = 0.35, linetype = "dashed") +
      geom_text(data = data.frame(model = tail(model_labels, 1)), aes(x = model),
                y = 32, label = "33%", nudge_x = 0.42, inherit.aes = FALSE,
                color = "#D62728", hjust = 1, vjust = 1, size = 2.7)
  }
  plot +
    geom_violin(aes(fill = model), trim = TRUE, width = 0.78, color = "#696969", linewidth = 0.45) +
    geom_boxplot(width = 0.17, outlier.shape = NA, fill = "white", color = "#333333", linewidth = 0.45) +
    scale_fill_manual(values = palette, guide = "none") +
    scale_y_continuous(breaks = seq(0, 100, 20), limits = c(0, 100), expand = c(0, 0)) +
    facet_wrap(~metric, ncol = 1) +
    labs(x = NULL, y = y_label) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid = element_blank(), panel.border = element_rect(color = "#555555", linewidth = 0.5),
      panel.spacing.y = unit(9, "mm"), strip.background = element_blank(),
      strip.text = element_text(size = 11, margin = margin(b = 4)),
      axis.text = element_text(color = "#222222"),
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)
    )
}

#### ---- Standardize each cell type within each metric ---- ####
standardize <- function(metric, title) {
  cells <- celltypes$celltype
  positions <- outer(cells, methods, paste)
  values <- matrix(score_table[[metric]][match(as.vector(positions), key)], nrow = length(cells))
  standard_deviation <- apply(values, 1, sd)
  z_score <- t(scale(t(values)))
  z_score[standard_deviation == 0, ] <- 0
  centered <- sweep(values, 1, rowMeans(values), "-")
  expected <- sweep(centered, 1, ifelse(standard_deviation == 0, 1, standard_deviation), "/")
  stopifnot(all(is.finite(z_score)), max(abs(z_score - expected)) < 1e-10)
  data.frame(
    celltype = rep(cells, times = length(methods)),
    model = rep(model_labels, each = length(cells)),
    metric = title, score = as.vector(values), row_z = as.vector(z_score)
  )
}
heatmap_data <- do.call(rbind, Map(standardize, metrics, metric_labels))
stopifnot(nrow(heatmap_data) == 600L)
write.table(transform(plot_values, model = gsub("\\n", " ", model)), file.path(output, "tables/epiaging_performance/test_scores.tsv"),
            row.names = FALSE, quote = FALSE, sep = "\t")
write.table(transform(heatmap_data, model = gsub("\\n", " ", model)), file.path(output, "tables/epiaging_performance/celltype_heatmap.tsv"),
            row.names = FALSE, quote = FALSE, sep = "\t")

heatmap_data$celltype <- factor(heatmap_data$celltype, levels = rev(celltypes$celltype))
heatmap_data$model <- factor(heatmap_data$model, levels = model_labels)
heatmap_data$metric <- factor(heatmap_data$metric, levels = metric_labels)
limit <- max(1, ceiling(max(abs(heatmap_data$row_z)) * 2) / 2)
tissue_labels <- c(
  muscle = "Muscle", bat = "BAT", braincb = "Cerebellum", brainhip = "Hippocampus",
  liver = "Liver", colon = "Colon", heart = "Heart", kidney = "Kidney",
  testis = "Testis", brainfc = "Frontal cortex", skin = "Skin", lung = "Lung", spleen = "Spleen"
)
format_celltype <- function(celltype) {
  tissue <- sub("_.*$", "", celltype)
  label <- gsub("_", " ", sub("^[^_]+_", "", celltype))
  stopifnot(all(tissue %in% names(tissue_labels)))
  paste(unname(tissue_labels[tissue]), label)
}
heatmap <- ggplot(heatmap_data, aes(model, celltype, fill = row_z)) +
  geom_tile(color = "#222222", linewidth = 0.25) +
  facet_wrap(~metric, nrow = 1) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(labels = format_celltype, expand = c(0, 0)) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "#FFFFFF", high = "#B2182B", limits = c(-limit, limit),
    breaks = c(-limit, limit), labels = c("low", "high"),
    name = "performance", guide = guide_colorbar(barheight = unit(14, "mm"))
  ) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid = element_blank(), panel.spacing.x = unit(4, "mm"),
    axis.text = element_text(color = "black"),
    axis.text.y = element_text(size = 8), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    legend.position = "bottom", strip.text = element_text(size = 10, margin = margin(b = 4))
  )

#### ---- Save figures and verification ---- ####
save_panel <- function(plot, path, width, height) {
  ggsave(file.path(output, paste0(path, ".pdf")), plot, width = width, height = height, device = cairo_pdf)
  ggsave(file.path(output, paste0(path, ".png")), plot, width = width, height = height, dpi = 300, bg = "white")
}
save_panel(plot_violins(metric_labels[1:2], "Macro score", TRUE), main_figure_stem, 3.4, 5.2)
save_panel(heatmap, heatmap_stem, 8.5, 5.6)
save_panel(plot_violins(metric_labels[3:4], "Score"), supplement_figure_stem, 3.4, 4.9)
write_json(
  list(status = "passed", cells = 30, methods = methods, metrics = metrics, score_rows = nrow(plot_values),
       maximum_source_score_difference = snapshot_error, matrix_dimensions = c(30, 5), heatmap_cells = nrow(heatmap_data),
       row_z_tolerance = 1e-10),
  file.path(output, validation_file), pretty = TRUE, auto_unbox = TRUE, digits = NA
)
cat("Verified 600 scores and four rank-aligned 30 x 5 matrices against the frozen metrics.\n")
