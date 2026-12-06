#' @description Plot TE bp enrichment in H3K4me1-up windows by cell category (Fig. S8g).
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(jsonlite)
})

#### ---- Inputs and outputs for the 10 kb analysis ---- ####
project <- "/storage/zhangyanxiaoLab/suzhuojie/projects/pairedtag_27ac_4me1"
branch <- "H3K4me1/PePr_chromhmm/mapq0/scale"
coverage_path <- file.path(project, "result", branch,
                           "window10000/qvalue0.05/te_enrichment/TE_enrichment_top100.tsv")
ratios_path <- "results/validation/figs8g_te_bp_ratio.tsv"
summary_path <- "results/validation/figs8g_category_summary.tsv"
reference_path <- file.path(project, "logs", branch, "te_enrichment/validation.json")
figure_stem <- "results/figures/figureS8/figs8g"

#### ---- Read and validate matched random-background coverage ---- ####
reference <- fromJSON(reference_path)
expected <- reference$te_bp_coverage_by_class_median_order_horizontal
coverage <- fread(coverage_path)
stopifnot(nrow(coverage) == 100L, !anyDuplicated(coverage$celltype),
          all(coverage$window_bp == 10000L), all(coverage$pepr_stat == "reported_q"),
          all(coverage$pepr_cutoff == 0.05), all(coverage$fc_cutoff == 1.2),
          identical(coverage[te_bp_status == "NO_UP_WINDOWS", celltype], "brainHip:Lamp5_Gaba"))

#### ---- Recompute bp-level proportions, enrichment and category median order ---- ####
plot_data <- coverage[te_bp_status == "OK"]
plot_data[, log2_ratio := log2((up_te_bp / up_total_bp) / (random_te_bp / random_total_bp))]
stopifnot(nrow(plot_data) == 99L, all(is.finite(plot_data$log2_ratio)),
          isTRUE(all.equal(plot_data$log2_ratio, plot_data$log2_te_bp_ratio, tolerance = 1e-12)))
group_summary <- plot_data[, .(n = .N, median = median(log2_ratio)), by = category][order(-median)]
stopifnot(identical(group_summary$category, expected$class_order),
          identical(group_summary$n, expected$groups$n_finite),
          isTRUE(all.equal(group_summary$median, expected$groups$median_log2_ratio, tolerance = 1e-12)))
colors <- setNames(expected$groups$color, expected$groups$class)
plot_data[, group := factor(category, levels = rev(group_summary$category))]
violin_data <- plot_data[, if (uniqueN(log2_ratio) >= 2L) .SD, by = group]

#### ---- Plot enrichment by category ---- ####
figure <- ggplot(plot_data, aes(group, log2_ratio)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#59626B", linewidth = 0.45) +
  geom_violin(data = violin_data, aes(fill = group), trim = FALSE, scale = "width", width = 0.62,
              color = "#343A40", linewidth = 0.36) +
  geom_boxplot(width = 0.13, fill = "white", color = "#343A40", linewidth = 0.4,
               outlier.shape = NA) +
  scale_fill_manual(values = colors, guide = "none") +
  coord_flip() +
  labs(x = NULL, y = expression(log[2] * "(Up / random TE bp proportion)")) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())

#### ---- Save the plot data, summary, and figure ---- ####
fwrite(plot_data[, .(celltype, category, window_bp, up_total_bp, random_total_bp,
                      up_te_bp, random_te_bp, log2_ratio)],
       ratios_path, sep = "\t")
fwrite(group_summary, summary_path, sep = "\t")
ggsave(paste0(figure_stem, ".pdf"), figure, width = 4.0, height = 5.15,
       device = cairo_pdf, bg = "white")
ggsave(paste0(figure_stem, ".png"), figure, width = 4.0, height = 5.15,
       dpi = 300, bg = "white")
