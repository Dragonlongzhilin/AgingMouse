#' @description Draw per-mouse RNA CPM and masking probability differences (Fig. S9c, S9d).
library(ggplot2)
library(grid)
library(jsonlite)

#### ---- Paths and parameters ---- ####
project <- "/storage/zhangyanxiaoLab/suzhuojie/projects"
model <- file.path(project, "pairtag_model")
rna_source <- "/storage/zhangyanxiaoLab/longzhilin/Projects/AgingMouse/PairedTag/2.rnaLevel/differentialGeneAnalysis"
historical_log <- file.path(model, "logs/v5_correct_test_genes_histone_contributions/masking_plotting.log")
rna_path <- file.path(rna_source, "RNA.edgeR.list.rds")
sample_path <- file.path(rna_source, "RNA.condition.csv")
table_dir <- "results/tables/epiaging_masking"
probability_path <- file.path(table_dir, "selected_gene_probability_delta.tsv")
figure_dir <- "results/figures/figureS9"
marks <- c("H3K36me3", "H3K27ac", "H3K4me1", "H3K4me3", "H3K27me3", "H3K9me3")
targets <- list(
  figs9c = list(tissue = "BAT", celltype = "Brown_adipocytes", id = "bat_Brown_adipocytes", gene = "Foxo1",
                caption = "BAT Brown adipocytes", mice = 6, limits = c(-0.12, 0.93), y_ticks = seq(0, 0.8, 0.2)),
  figs9d = list(tissue = "liver", celltype = "Hepatocytes", id = "liver_Hepatocytes", gene = "Mup17",
                caption = "Liver hepatocytes", mice = 4, limits = c(-0.25, 0.75), y_ticks = seq(-0.2, 0.6, 0.2))
)
age_levels <- c("m3", "m27")

#### ---- Read sample CPM and metadata ---- ####
rna <- readRDS(rna_path)
samples <- read.csv(sample_path, check.names = FALSE)
probability <- read.delim(probability_path)
log_lines <- readLines(historical_log, warn = FALSE)

read_cpm <- function(target) {
  assay <- rna[[target$tissue]][[target$celltype]]
  meta <- samples[samples$tissue == target$tissue & samples$cellType == target$celltype, ]
  pattern <- paste0("^", gsub("_", "-", target$celltype, fixed = TRUE), "-(Young|Old)-")
  columns <- grep(pattern, colnames(assay), value = TRUE)
  stopifnot(target$gene %in% rownames(assay), !anyDuplicated(meta$label), setequal(columns, meta$label))
  meta <- meta[match(columns, meta$label), ]
  age <- factor(meta$age_group, levels = c("Young", "Old"), labels = age_levels)
  values <- data.frame(
    sample = columns, mouse = meta$sample, age = age, gene_cpm = as.numeric(assay[target$gene, columns])
  )
  stopifnot(!anyNA(values), all(is.finite(values$gene_cpm)), all(values$gene_cpm >= 0))
  if (anyDuplicated(values$mouse)) {
    stopifnot(all(vapply(split(values$age, values$mouse), function(labels) length(unique(labels)) == 1L, logical(1))))
    per_mouse <- aggregate(gene_cpm ~ mouse + age, data = values, FUN = mean)
    per_mouse <- per_mouse[order(per_mouse$age, per_mouse$mouse), ]
    per_mouse$sample <- vapply(per_mouse$mouse, function(mouse) paste(values$sample[values$mouse == mouse], collapse = ";"),
                              character(1))
  } else {
    per_mouse <- values
  }
  stopifnot(all(table(per_mouse$age) == target$mice), !anyDuplicated(per_mouse$mouse))

  reference <- read.delim(file.path(model, "output/EpiAging_AT_v3_dual5fold/01_processed", target$id, "gene_metadata.tsv"))
  reference <- reference[reference$gene_id == target$gene, ]
  stopifnot(
    nrow(reference) == 1L, reference$label == 2L,
    abs(reference$logFC - assay[target$gene, "logFC"]) < 1e-12,
    isTRUE(all.equal(reference$fdr, assay[target$gene, "fdr"], tolerance = 1e-12))
  )
  event <- paste0('"event"[[:space:]]*:[[:space:]]*"', tolower(target$gene), '_cpm_inputs"')
  baseline <- fromJSON(tail(grep(event, log_lines, value = TRUE), 1))$samples
  reference_order <- match(per_mouse$mouse, baseline$mouse)
  stopifnot(
    !anyNA(reference_order), !anyDuplicated(reference_order),
    identical(as.character(per_mouse$age), baseline$age[reference_order]),
    max(abs(per_mouse$gene_cpm - baseline$gene_cpm[reference_order])) < 1e-10
  )
  per_mouse
}

#### ---- Build the CPM and masking plots ---- ####
panel_theme <- theme_classic(base_size = 10) +
  theme(axis.text = element_text(color = "black"), legend.position = "none")

make_plots <- function(target, cpm) {
  selected <- probability[probability$gene == target$gene & probability$celltype == target$id, ]
  selected$mark <- factor(selected$mark, levels = marks)
  selected$direction <- ifelse(selected$delta_p_true >= 0, "positive", "negative")
  text_offset <- 0.035 * diff(target$limits)
  selected$label_y <- selected$delta_p_true + ifelse(selected$direction == "positive", text_offset, -text_offset)
  stopifnot(nrow(selected) == 6L, identical(as.character(selected$mark), marks), all(selected$fold == 5L))

  cpm_plot <- ggplot(cpm, aes(age, gene_cpm, color = age)) +
    geom_boxplot(width = 0.6, outlier.shape = NA, linewidth = 0.5) +
    scale_color_manual(values = c(m3 = "blue3", m27 = "red3")) +
    labs(x = NULL, y = "CPM") + panel_theme
  bars <- ggplot(selected, aes(mark, delta_p_true, fill = direction)) +
    geom_hline(yintercept = 0, color = "grey60", linewidth = 0.4) +
    geom_col(width = 0.72, color = "#444444", linewidth = 0.3) +
    geom_text(aes(y = label_y, label = sprintf("%.4f", delta_p_true)), size = 2.25) +
    scale_fill_manual(values = c(positive = "#C03A4A", negative = "#3B6FB6")) +
    scale_y_continuous(breaks = target$y_ticks) +
    coord_cartesian(ylim = target$limits) +
    labs(x = NULL, y = expression(Delta * P[true])) + panel_theme +
    theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 7.2))
  box_data <- ggplot_build(cpm_plot)$data[[1]]
  for (i in seq_along(age_levels)) {
    expected <- quantile(cpm$gene_cpm[cpm$age == age_levels[i]], c(0.25, 0.5, 0.75), names = FALSE)
    stopifnot(max(abs(as.numeric(box_data[i, c("lower", "middle", "upper")]) - expected)) < 1e-10)
  }
  list(cpm = cpm_plot, bars = bars)
}

draw_panel <- function(target, plots) {
  grid.newpage()
  title <- bquote(.(target$caption) ~ italic(.(target$gene)))
  grid.text(title, y = 0.95, gp = gpar(fontsize = 11))
  pushViewport(viewport(
    y = 0.44, height = 0.87,
    layout = grid.layout(1, 2, widths = unit(c(1.1, 2.3), "null"))
  ))
  print(plots$cpm, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(plots$bars, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  popViewport()
}

#### ---- Save the new figures and CPM tables ---- ####
for (panel in names(targets)) {
  target <- targets[[panel]]
  cpm <- read_cpm(target)
  plots <- make_plots(target, cpm)
  stem <- file.path(figure_dir, panel)
  cairo_pdf(paste0(stem, ".pdf"), width = 5, height = 2.5)
  draw_panel(target, plots)
  dev.off()
  png(paste0(stem, ".png"), width = 5, height = 2.5, units = "in", res = 300, type = "cairo", bg = "white")
  draw_panel(target, plots)
  dev.off()
  write.table(cpm, file.path(table_dir, paste0(target$gene, "_mouse_cpm.tsv")),
              row.names = FALSE, sep = "\t", quote = FALSE)
  cat(target$gene, "verified against historical per-mouse CPM and boxplot quartiles.\n")
}
