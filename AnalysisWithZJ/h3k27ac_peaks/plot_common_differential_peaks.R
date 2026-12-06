#!/usr/local/bin/Rscript
#' @description Summarize the recurrence of age-associated H3K27ac peaks (Fig. 4a).

library(data.table)
library(ggplot2)

#### ---- Inputs and display settings ---- ####

table_dir <- "results/tables/h3k27ac_peaks"
output_stem <- "results/figures/figure4/fig4a"
label_positions <- data.table(
  gene = c("Pisd-ps3", "Skap2", "H2-K1", "Nr3c2", "Cenpk", "Sema6d", "Sox4"),
  label_x = c(9, 14, 23, 26, 27, 28, 34),
  label_y = c(63, 54, 46, 37, 26, 17, 8)
)
colors <- c("#3B6FB6", "#F4F1EB", "#D84A45")

#### ---- Read and prepare plotting data ---- ####

counts <- fread(file.path(table_dir, "differential_peak_grid.tsv"))
label_table <- fread(file.path(table_dir, "peak_labels.tsv"))
labels <- merge(
  label_positions, label_table[, !c("label_x", "label_y")],
  by = "gene", sort = FALSE
)
stopifnot(nrow(counts) == 296L, sum(counts$n) == 379549L, nrow(labels) == 7L,
          all(labels$is_tss), !anyDuplicated(labels$actual_region))
labels[, label := paste(paste(gene, "TSS"), actual_region, sep = "\n")]
axis_max <- ceiling(max(counts$decreased_num, counts$increased_num) / 5) * 5

#### ---- Plot the peak recurrence ---- ####

peak_plot <- ggplot(counts, aes(decreased_num, increased_num)) +
  geom_point(aes(color = log10_n, size = log10_n)) +
  geom_segment(data = labels, aes(x = label_x - 1, y = label_y - 1,
                                 xend = decreased_num, yend = increased_num),
               linewidth = 0.23, color = "grey60") +
  geom_point(data = unique(labels[, .(decreased_num, increased_num)]), shape = 21,
             fill = NA, color = "black", size = 2.5, stroke = 0.4) +
  geom_text(data = labels, aes(x = label_x, y = label_y, label = label),
            hjust = 0, size = 2.5, lineheight = 0.95) +
  scale_color_gradientn(name = "Log10\n(# of peaks)", colours = colors, breaks = 0:4) +
  scale_size_continuous(range = c(1, 3), guide = "none") +
  scale_x_continuous(breaks = seq(0, axis_max, 20), limits = c(0, axis_max), expand = expansion(add = 1)) +
  scale_y_continuous(breaks = seq(0, axis_max, 20), limits = c(0, axis_max), expand = expansion(add = 1)) +
  coord_equal(clip = "off") +
  labs(title = "H3K27ac", x = "# of cell types with\ndecreased accessibility",
       y = "# of cell types with\nincreased accessibility") +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(hjust = 0.5), legend.position = "right",
        plot.margin = margin(8, 12, 8, 8))

#### ---- Save the figure ---- ####
ggsave(paste0(output_stem, ".pdf"), peak_plot, width = 5.35, height = 4.55,
       device = cairo_pdf, bg = "white")
ggsave(paste0(output_stem, ".png"), peak_plot, width = 5.35, height = 4.55,
       dpi = 300, bg = "white")
