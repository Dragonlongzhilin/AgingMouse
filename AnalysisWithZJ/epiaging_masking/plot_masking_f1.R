#' @description Plot Top30 F1 decrease after one histone mark is masked (Fig. 5e).
library(ggplot2)

#### ---- Paths and plot parameters ---- ####
project <- "/storage/zhangyanxiaoLab/suzhuojie/projects/pairedtag_code_organization"
results <- file.path(project, "results")
marks <- c("H3K36me3", "H3K27ac", "H3K4me1", "H3K4me3", "H3K27me3", "H3K9me3")
colors <- c(Up = "#C88F8A", Down = "#8FA7BB")
limits <- c(-10, 30)

#### ---- Read and validate the plotting data ---- ####
data <- read.delim(file.path(results, "tables/epiaging_masking/class_f1_decrease.tsv"))
stopifnot(
  nrow(data) == 360L, length(unique(data$celltype)) == 30L,
  !anyDuplicated(data[c("celltype", "mark", "label")]),
  max(abs(data$delta_pp - 100 * (data$full_f1 - data$masked_f1))) < 1e-10,
  all(data$delta_pp >= limits[1] & data$delta_pp <= limits[2])
)
data$mark <- factor(data$mark, levels = marks)
data$group <- factor(data$label, levels = c("up", "down"), labels = c("Up", "Down"))
stopifnot(!anyNA(data$mark), all(table(data$mark, data$group) == 30L))

#### ---- Plot and verify the grouped distribution ---- ####
plot <- ggplot(data, aes(mark, delta_pp)) +
  geom_violin(aes(fill = group), width = 0.8, trim = TRUE, color = "black",
              position = position_dodge(0.9), linewidth = 0.45) +
  geom_boxplot(aes(group = interaction(mark, group)), width = 0.18, outlier.shape = NA,
               fill = "white", color = "black", position = position_dodge(0.9), linewidth = 0.45) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.35) +
  scale_fill_manual(values = colors, name = NULL) +
  scale_y_continuous(breaks = seq(-10, 30, 10)) +
  coord_cartesian(ylim = limits, expand = FALSE) +
  labs(x = NULL, y = "F1 decrease (%)") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(), axis.text = element_text(color = "black"),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    legend.position = "top", plot.margin = margin(6, 9, 6, 9)
  )
boxes <- ggplot_build(plot)$data[[2]]
stopifnot(nrow(boxes) == 12L)
for (i in seq_len(nrow(boxes))) {
  x <- as.numeric(boxes$x[i])
  mark <- marks[round(x)]
  group <- if (x < round(x)) "Up" else "Down"
  selected <- data$delta_pp[data$mark == mark & data$group == group]
  expected <- quantile(selected, c(0.25, 0.5, 0.75), names = FALSE)
  stopifnot(length(selected) == 30L, max(abs(as.numeric(boxes[i, c("lower", "middle", "upper")]) - expected)) < 1e-10)
}

#### ---- Save the paper panel ---- ####
ggsave(file.path(results, "figures/figure5/fig5e.pdf"), plot, width = 3.75, height = 3.15, device = cairo_pdf)
ggsave(file.path(results, "figures/figure5/fig5e.png"), plot, width = 3.75, height = 3.15, dpi = 300, bg = "white")
cat("Verified the 12 Up/Down quartiles over 30 cell types per group.\n")
