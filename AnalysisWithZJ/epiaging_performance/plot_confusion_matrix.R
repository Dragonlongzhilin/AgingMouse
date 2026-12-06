#' @description Plot the pooled Top30 Full prediction precision matrix (Fig. 5d).
library(ggplot2)
library(jsonlite)

#### ---- Paths and parameters ---- ####
project <- "/storage/zhangyanxiaoLab/suzhuojie/projects"
top30 <- file.path(project, "pairtag_model/output/EpiAging_AT_v5/Top30_results")
counts_path <- file.path(top30, "summary/performance/tables/pooled_confusion_counts.tsv")
table_path <- "results/tables/epiaging_performance/pooled_precision.tsv"
figure_stem <- "results/figures/figure5/fig5d"
validation_path <- "results/validation/epiaging_confusion.json"
classes <- c("Stable", "Up", "Down")
expected_counts <- matrix(c(10808L, 6149L, 5619L, 5428L, 16269L, 2861L, 5179L, 2656L, 12756L), 3, byrow = TRUE)
expected_display <- matrix(c(50.5, 25.3, 24.2, 24.5, 64.9, 10.6, 26.5, 13.5, 60.1), 3, byrow = TRUE)

#### ---- Pool the counts, then normalize by predicted class ---- ####
counts <- read.delim(counts_path)
full_counts <- counts[counts$method == "full", ]
stopifnot(
  nrow(full_counts) == 270L, length(unique(full_counts$celltype)) == 30L,
  !anyDuplicated(full_counts[c("celltype", "true_label", "pred_label")]),
  all(full_counts$count >= 0), sum(full_counts$count) == 67725L
)
pooled <- matrix(as.integer(xtabs(count ~ true_label + pred_label, full_counts)), nrow = 3)
stopifnot(all(pooled == expected_counts))
prediction_rows <- t(pooled)
precision <- 100 * sweep(prediction_rows, 1, rowSums(prediction_rows), "/")
stopifnot(all(round(precision, 1) == expected_display), max(abs(rowSums(precision) - 100)) < 1e-12)
plot_data <- expand.grid(predicted = classes, observed = classes, stringsAsFactors = FALSE)
plot_data$count <- as.vector(prediction_rows)
plot_data$percent <- as.vector(precision)
plot_data$label <- sprintf("%.1f", plot_data$percent)
precision_table <- plot_data
plot_data$predicted <- factor(plot_data$predicted, levels = rev(classes))
plot_data$observed <- factor(plot_data$observed, levels = classes)

#### ---- Plot the precision matrix ---- ####
plot <- ggplot(plot_data, aes(observed, predicted, fill = percent)) +
  geom_tile(color = "#1f252d", linewidth = 0.55) +
  geom_text(aes(label = label), size = 3.5) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  scale_fill_gradientn(
    colors = c("#F7FBFF", "#D8ECF3", "#51A9CC", "#1087B8", "#145581"),
    values = c(0, 0.20, 0.50, 0.65, 1), limits = c(0, 100), breaks = c(0, 100), name = "Prec."
  ) +
  coord_fixed() +
  labs(x = "True", y = "Predicted") +
  theme_classic(base_size = 11) +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(), axis.text = element_text(color = "black"),
    legend.key.height = unit(5, "mm"), legend.key.width = unit(2.7, "mm")
  )

#### ---- Save the precision table, figure, and verification ---- ####
write.table(precision_table, table_path, row.names = FALSE, quote = FALSE, sep = "\t")
ggsave(paste0(figure_stem, ".pdf"), plot, width = 3, height = 2.6, device = cairo_pdf)
ggsave(paste0(figure_stem, ".png"), plot, width = 3, height = 2.6, dpi = 300, bg = "white")
write_json(
  list(status = "passed", observations = sum(pooled), cells = 30,
       raw_true_by_predicted = unname(pooled), displayed_predicted_by_true = unname(round(precision, 1))),
  validation_path, pretty = TRUE, auto_unbox = TRUE
)
cat("Verified all pooled counts and displayed precision values against the Top30 baseline.\n")
