#' @description Plot C1 enrichment and direction composition in H3K4me1 peaks (Fig. 4i, 4j).
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
  library(jsonlite)
})

#### ---- Inputs, outputs, and analysis settings ---- ####
project <- "/storage/zhangyanxiaoLab/suzhuojie/projects/pairedtag_27ac_4me1"
branch <- "H3K4me1/PePr_chromhmm/mapq0/scale/window10000/qvalue0.05/peak_overlap_weighted"
logs <- file.path(project, "logs", branch)
fisher_path <- "results/validation/fig4i_fisher_statistics.tsv"
heatmap_path <- "results/validation/fig4j_c1_heatmaps.tsv"
ranked_stem <- "results/figures/figure4/fig4i"
heatmap_stem <- "results/figures/figure4/fig4j"
fisher_reference_path <- file.path(logs, "genome_background/pseudocount1/validation.json")
heatmap_reference_path <- file.path(logs, "up_down_composition/AB_extremes5_heatmap_validation.json")

#### ---- Read the frozen analysis tables ---- ####
reference_fisher <- fromJSON(fisher_reference_path)
reference_heatmaps <- fromJSON(heatmap_reference_path, simplifyVector = FALSE)

#### ---- Recompute Fisher tests with the original +1 correction ---- ####
fisher <- as.data.table(reference_fisher$fisher)
stopifnot(nrow(fisher) == 99L, reference_fisher$pseudocount == 1L,
          all(fisher$raw_n_up > 0))
raw_columns <- c("raw_up_inside", "raw_up_outside", "raw_genome_inside", "raw_genome_outside")
corrected_columns <- c("a_up_C1", "b_up_outside", "c_genome_C1", "d_genome_outside")
raw_counts <- as.matrix(fisher[, ..raw_columns])
corrected_counts <- as.matrix(fisher[, ..corrected_columns])
stopifnot(all(corrected_counts == raw_counts + 1L))

tests <- lapply(seq_len(nrow(fisher)), function(index) {
  contingency <- matrix(corrected_counts[index, ], nrow = 2, byrow = TRUE)
  fisher.test(contingency, alternative = "two.sided", conf.int = FALSE)
})
fisher[, odds_ratio := vapply(tests, function(test) unname(test$estimate), numeric(1L))]
fisher[, p_value := vapply(tests, function(test) test$p.value, numeric(1L))]
stopifnot(isTRUE(all.equal(fisher$odds_ratio, fisher$or_fisher, tolerance = 1e-12)),
          isTRUE(all.equal(fisher$p_value, fisher$fisher_p_two_sided, tolerance = 1e-12)))
fisher[, log2_odds_ratio := log2(odds_ratio)]
fisher <- fisher[match(reference_fisher$point_order, celltype)]
stopifnot(all(diff(fisher$log2_odds_ratio) >= 0))
fisher[, rank := seq_len(.N)]
fisher[, significance := fifelse(p_value >= 0.05, "Not significant",
                                 fifelse(log2_odds_ratio > 0, "Positive", "Negative"))]

#### ---- Label positions are defined once in descending plot order ---- ####
upper <- c(
  "brainFC:L5_NP_Glut" = "Frontal cortex:L5_NP_Glut",
  "brainHip:Vip_Gaba" = "Hippocampus:Vip_Gaba",
  "brainFC:L23_IT_ENTl_Glut" = "Frontal cortex:L23_IT_ENTl_Glut",
  "brainFC:L5_ET_Glut" = "Frontal cortex:L5_ET_Glut",
  "brainFC:Pvalb_Gaba" = "Frontal cortex:Pvalb_Gaba"
)
lower <- c(
  "kidney:Fibroblasts" = "Kidney:Fibroblasts",
  "liver:Vascular_endothelial_cells" = "Liver:Vascular_endothelial_cells",
  "liver:Hepatic_stellate_cells" = "Liver:Hepatic_stellate_cells",
  "brainFC:MicrogliaBAM" = "Frontal cortex:Microgliabam",
  "muscle:Pericytes" = "Muscle:Pericytes"
)
extra <- c("kidney:Myeloid_cells" = "Kidney:Myeloid cells", "BAT:Brown_adipocytes" = "BAT:Brown adipocytes")
annotation <- rbindlist(list(
  data.table(celltype = names(upper), text = unname(upper), x = 59,
             y = c(5.38, 4.53, 3.65, 2.75, 1.78), justification = 1),
  data.table(celltype = names(lower), text = unname(lower), x = 25,
             y = c(-3.55, -4.29, -5.03, -5.78, -6.52), justification = 0),
  data.table(celltype = names(extra), text = unname(extra), x = c(22, 81),
             y = c(-2.83, 0.48), justification = c(0, 1))
))
annotation <- merge(annotation, fisher[, .(celltype, rank, log2_odds_ratio, significance)],
                    by = "celltype", all.x = TRUE, sort = FALSE)
stopifnot(nrow(annotation) == 12L, !anyNA(annotation$rank))
signal_colors <- c(Positive = "#CC4026", Negative = "#2F70B7", "Not significant" = "#808080")
accent <- c(names(extra), "brainFC:Pvalb_Gaba")
annotation[, ink := fifelse(celltype %chin% accent, signal_colors[significance], "#1C1C1C")]

#### ---- Figure 4i: ranked effects and neuronal class strip ---- ####
category_colors <- c(Glutamatergic = "#D46026", GABAergic = "#C684B8")
fisher[, strip := fifelse(category %chin% names(category_colors), category_colors[category], "#FFFFFF")]
ranked_plot <- ggplot(fisher, aes(rank, log2_odds_ratio)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.35) +
  geom_segment(data = annotation, aes(x = x, y = y, xend = rank, yend = log2_odds_ratio),
               inherit.aes = FALSE, color = "#A5A5A5", linewidth = 0.25) +
  geom_point(aes(color = significance), size = 1.02) +
  geom_text(data = annotation, aes(x, y, label = text, hjust = justification),
            inherit.aes = FALSE, color = annotation$ink, size = 2.5) +
  scale_color_manual(values = signal_colors, breaks = c("Positive", "Negative"),
                     labels = c("P<0.05 Positive", "P<0.05 Negative"), name = NULL) +
  scale_y_continuous(breaks = seq(-6, 4, 2)) +
  scale_x_continuous(limits = c(0.5, 99.5), expand = c(0, 0), breaks = NULL) +
  coord_cartesian(ylim = c(-7.1, 6), expand = FALSE) +
  labs(title = "H3K4me1 Up vs genome background",
       x = NULL, y = expression(log[2] * "(Odds ratio)")) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(), legend.position = "top", legend.spacing.y = unit(0, "pt"),
        plot.title = element_text(hjust = 0.5), axis.ticks.x = element_blank(),
        plot.margin = margin(3, 8, 2, 5))

draw_ranked <- function() {
  grid.newpage()
  print(ranked_plot, vp = viewport(x = 0.5, y = 0.56, width = 0.99, height = 0.88))
  x <- 0.127 + (fisher$rank - 0.5) * 0.841 / nrow(fisher)
  grid.rect(x = x, y = 0.095, width = 0.841 / nrow(fisher), height = 0.027,
            gp = gpar(fill = fisher$strip, col = NA))
  grid.rect(x = (0.127 + 0.968) / 2, y = 0.095, width = 0.841, height = 0.027,
            gp = gpar(fill = NA, col = "black"))
  grid.text("Category", x = 0.115, y = 0.095, just = "right", gp = gpar(fontsize = 7.4))
  legend_x <- c(0.41, 0.71)
  grid.rect(x = legend_x, y = 0.043, width = 0.027, height = 0.027,
            gp = gpar(fill = unname(category_colors), col = NA))
  grid.text(names(category_colors), x = legend_x + 0.026, y = 0.043,
            just = "left", gp = gpar(fontsize = 8.4))
}

#### ---- Figure 4j: two column-normalized direction tables ---- ####
selected_celltypes <- c("brainFC:Pvalb_Gaba", "kidney:Myeloid_cells")
selected_names <- c("Frontal cortex:Pvalb Gaba", "Kidney:Myeloid cells")
records <- setNames(reference_heatmaps$heatmap_records,
                    vapply(reference_heatmaps$heatmap_records, function(record) record$celltype,
                           character(1L)))
heatmaps <- rbindlist(lapply(seq_along(selected_celltypes), function(index) {
  record <- records[[selected_celltypes[index]]]
  counts <- unlist(record$display_counts_rowwise)
  denominator <- rep(unlist(record$column_denominators), 2)
  percentages <- 100 * counts / denominator
  stopifnot(isTRUE(all.equal(percentages, unlist(record$display_percent_rowwise), tolerance = 1e-12)),
            identical(sprintf("%.1f%%", percentages), unlist(record$display_labels_rowwise)))
  data.table(
    celltype = selected_names[index],
    direction = rep(c("Up", "Down"), each = 2),
    overlap = rep(c("Outside", "Inside"), 2),
    counts = counts, denominator = denominator, percentage = percentages
  )
}))
heatmaps[, direction := factor(direction, levels = c("Down", "Up"))]
heatmaps[, overlap := factor(overlap, levels = c("Outside", "Inside"))]
heatmaps[, celltype := factor(celltype, levels = selected_names)]

draw_heatmaps <- function() {
  grid.newpage()
  colors <- scales::div_gradient_pal(low = "#2E67A0", mid = "#F6F4F2", high = "#C93A3C")
  for (index in 1:2) {
    cells <- heatmaps[celltype == selected_names[index]]
    y_bottom <- c(0.65, 0.20)[index]
    x_left <- 0.25
    width <- 0.57
    height <- 0.23
    x <- x_left + (as.integer(cells$overlap) - 0.5) * width / 2
    y <- y_bottom + (as.integer(cells$direction) - 0.5) * height / 2
    grid.rect(x = x, y = y, width = width / 2, height = height / 2,
              gp = gpar(fill = colors(cells$percentage / 100), col = "#111111", lwd = 1))
    grid.text(sprintf("%.1f%%", cells$percentage), x = x, y = y, gp = gpar(fontsize = 10))
    grid.text(selected_names[index], x = 0.53, y = y_bottom + height + 0.041,
              gp = gpar(fontsize = 10))
    grid.text(c("Down", "Up"), x = x_left - 0.058,
              y = y_bottom + height * c(0.25, 0.75), rot = 90, gp = gpar(fontsize = 9))
    grid.text("H3K4me1", x = x_left - 0.125, y = y_bottom + height / 2,
              rot = 90, gp = gpar(fontsize = 9))
    grid.text(c("Outside", "Inside"), x = x_left + width * c(0.25, 0.75),
              y = y_bottom - 0.037, gp = gpar(fontsize = 9))
    grid.text("H3K9me3-C1", x = x_left + width / 2, y = y_bottom - 0.078,
              gp = gpar(fontsize = 9))
  }
}

save_grid <- function(draw, stem, width, height) {
  cairo_pdf(paste0(stem, ".pdf"), width = width, height = height, bg = "white")
  draw()
  invisible(dev.off())
  png(paste0(stem, ".png"), width = width, height = height, units = "in", res = 300, type = "cairo")
  draw()
  invisible(dev.off())
}

#### ---- Save tables and vector/raster figures ---- ####
fwrite(fisher, fisher_path, sep = "\t")
fwrite(heatmaps, heatmap_path, sep = "\t")
save_grid(draw_ranked, ranked_stem, 6.0, 4.85)
save_grid(draw_heatmaps, heatmap_stem, 2.5, 4.35)
