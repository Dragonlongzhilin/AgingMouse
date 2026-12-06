#!/usr/local/bin/Rscript
#' @description Plot tested peaks with their recorded manuscript coordinates (Fig. 4b, S8a).

library(data.table)
library(ggplot2)
library(cowplot)

#### ---- Inputs and display settings ---- ####

table_dir <- "results/tables/h3k27ac_peaks"
main_stem <- "results/figures/figure4/fig4b"
supplement_stem <- "results/figures/figureS8/figs8a"
main_width <- 7.6
supplement_width <- 16.3
main_genes <- c("Skap2", "Sema6d")
supplementary_genes <- c("Pisd-ps3", "H2-K1", "Nr3c2", "Cenpk", "Sox4")
tissue_labels <- c(
  BAT = "BAT", heart = "Heart", brainCB = "Cerebellum", kidney = "Kidney",
  brainHip = "Hippocampus", muscle = "Muscle", liver = "Liver", colon = "Colon",
  brainFC = "Frontal cortex", testis = "Testis", lung = "Lung", spleen = "Spleen", skin = "Skin"
)
category_colors <- c(
  Glutamatergic = "#D46026", GABAergic = "#C684B8", Glial = "#46732E",
  Myeloid = "#E6A023", Lymphoid = "#039E73", Endothelial = "#197EC0",
  Epithelial = "#CE3D32", Stromal = "#4DBBD5", Adipose = "#3B5BA1",
  Muscle = "#AE2766", Germline = "#036473", Others = "#80796B"
)
upper_left_legend <- c("Skap2", "Sema6d")
pvalue_breaks <- list(
  Skap2 = 1:5, Sema6d = c(0.5, 1, 1.5, 2), "Pisd-ps3" = c(5, 10),
  "H2-K1" = 1:3, Nr3c2 = 1:5, Cenpk = 1:3, Sox4 = c(0.5, 1, 1.5, 2, 2.5)
)

#### ---- Read and prepare plotting data ---- ####

statistics <- fread(file.path(table_dir, "tss_peak_statistics.tsv"))
panels <- fread(file.path(table_dir, "tss_peak_panels.tsv"))

plot_peak <- function(gene_name, x_label) {
  panel <- panels[gene == gene_name]
  peak <- copy(statistics[gene == gene_name & peak_present])
  tissue_order <- strsplit(panel$tissues_top_to_bottom, ";", fixed = TRUE)[[1L]]
  stopifnot(nrow(panel) == 1L, setequal(tissue_order, peak$tissue),
            all(tissue_order %in% names(tissue_labels)),
            all(peak$category %in% names(category_colors)))
  peak[, tissue_plot := factor(tissue, levels = rev(tissue_order))]
  x_bound <- max(8, ceiling(max(abs(peak$logFC))))
  legend_position <- c(0.18, 0.20)
  if (gene_name %in% upper_left_legend) legend_position <- c(0.18, 0.83)
  if (gene_name == "Sox4") legend_position <- c(0.81, 0.83)
  if (gene_name == "Pisd-ps3") legend_position <- c(0.80, 0.17)

  ggplot(peak, aes(logFC, tissue_plot, fill = category, size = minus_log10_PValue)) +
    geom_vline(xintercept = 0, color = "grey50", linetype = "dashed", linewidth = 0.32) +
    geom_point(shape = 21, color = "black", stroke = 0.32) +
    geom_point(data = peak[pvalue_significant == TRUE], shape = 21, color = "#E62117",
               stroke = 0.72, show.legend = FALSE) +
    scale_fill_manual(values = category_colors, guide = "none") +
    scale_size_continuous(name = "-Log10\n(P value)", range = c(1.2, 3.8),
                          breaks = pvalue_breaks[[gene_name]]) +
    scale_y_discrete(labels = tissue_labels, expand = expansion(add = 0.75)) +
    scale_x_continuous(breaks = c(-5, 0, 5), limits = c(-x_bound, x_bound),
                       expand = expansion(add = 0.15)) +
    guides(size = guide_legend(override.aes = list(shape = 21, fill = NA, color = "black"),
                                title.position = "top")) +
    labs(title = bquote(italic(.(gene_name)) ~ "TSS"), subtitle = panel$actual_region,
         x = x_label, y = NULL) +
    theme_bw(base_size = 10) +
    theme(panel.grid = element_blank(), axis.ticks.y = element_blank(),
          plot.title = element_text(size = 12), plot.subtitle = element_text(size = 9),
          legend.position = legend_position, legend.background = element_rect(fill = NA, color = NA),
          legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0),
          legend.key = element_rect(fill = NA, color = NA),
          legend.key.height = grid::unit(9, "pt"),
          legend.key.width = grid::unit(8, "pt"),
          legend.spacing.y = grid::unit(0, "pt"),
          legend.title = element_text(size = 7, lineheight = 0.85),
          legend.text = element_text(size = 7))
}

#### ---- Draw a common legend and combine the panels ---- ####

legend_data <- data.frame(
  category = factor(names(category_colors), levels = names(category_colors)), x = 0, y = 0
)
category_legend <- get_legend(
  ggplot(legend_data, aes(x, y, fill = category)) +
    geom_point(shape = 21, size = 2.2, color = "black", stroke = 0.35) +
    scale_fill_manual(values = category_colors, name = NULL) +
    theme_void() +
    theme(legend.position = "right", legend.text = element_text(size = 8),
          legend.key.height = grid::unit(12, "pt"),
          legend.key.width = grid::unit(12, "pt"))
)
significance_legend <- get_legend(
  ggplot(data.frame(status = factor(c("ns.", "sig."), levels = c("ns.", "sig.")),
                    x = 0, y = 0),
         aes(x, y, color = status)) +
    geom_point(shape = 21, size = 2.2, stroke = 0.6) +
    scale_color_manual(values = c("ns." = "black", "sig." = "#E62117"), name = NULL) +
    theme_void() +
    theme(legend.position = "right", legend.text = element_text(size = 8),
          legend.key.height = grid::unit(12, "pt"),
          legend.key.width = grid::unit(12, "pt"))
)
common_legend <- plot_grid(category_legend, significance_legend, align = "v", ncol = 1,
                           rel_heights = c(6, 1))

#### ---- Combine and save the figures ---- ####
save_panels <- function(genes, x_label, output_stem, width) {
  plots <- lapply(genes, plot_peak, x_label = x_label)
  figure <- plot_grid(plotlist = c(plots, list(common_legend)), nrow = 1L,
                      rel_widths = c(rep(1, length(genes)), 0.48), align = "h", axis = "tb")
  ggsave(paste0(output_stem, ".pdf"), figure, width = width, height = 4.35,
         device = cairo_pdf, bg = "white")
  ggsave(paste0(output_stem, ".png"), figure, width = width, height = 4.35,
         dpi = 300, bg = "white")
}
save_panels(main_genes, "Log2(Old/Young)", main_stem, main_width)
save_panels(supplementary_genes, "log2(27m/3m)", supplement_stem, supplement_width)
