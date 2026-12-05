#!/usr/local/bin/Rscript
# Rebuild the differential H3K27ac summaries and the TSS point tables from
# the original edgeR results. Compare them with the frozen publication tables.

library(data.table)
setDTthreads(4L)

# ---- Inputs and settings ----

source_project <- "/storage/zhangyanxiaoLab/suzhuojie/projects/pairedtag_27ac_4me1"
edgeR_dir <- paste0("/storage/zhangyanxiaoLab/longzhilin/Projects/AgingMouse/PairedTag/",
                    "3.histoneLevel/H3K27ac/peak/mergePeak_zhuojie/differentialPeakAnalysis")
baseline_dir <- file.path(source_project, "result/H3K27ac")
summary_dir <- file.path(baseline_dir, "common_diff_peak_v2/tables")
output_dir <- "results/tables/h3k27ac_peaks"
validation_path <- "results/validation/h3k27ac_peak_stats.tsv"
genes <- c("Skap2", "Sema6d", "Pisd-ps3", "H2-K1", "Nr3c2", "Cenpk", "Sox4")
p_cutoff <- 0.05
log_fc_cutoff <- log2(1.2)
stat_columns <- c("logFC", "logCPM", "LR", "PValue", "fdr", "Region", "bcv")

# ---- Read the inputs ----

condition <- readRDS(file.path(edgeR_dir, "condition.rds"))
peaks <- readRDS(file.path(edgeR_dir, "diffPeak.list.rds"))
panels <- fread(file.path(baseline_dir, "highlighted_peak_dotplot_panels.tsv"))
panel_summary <- fread(file.path(baseline_dir, "highlighted_peak_dotplot_summary.tsv"))
frozen_labels <- fread(file.path(summary_dir, "common_diff_peak_selected_labels.tsv"))

stopifnot(length(peaks) == 195L, !anyDuplicated(names(peaks)),
          !anyDuplicated(condition$label),
          setequal(names(peaks), condition$tissue_cellType),
          setequal(condition$age_group, c("Young", "Old")),
          uniqueN(sub(":.*", "", names(peaks))) == 13L)
panels <- panels[match(genes, gene)]
frozen_labels <- frozen_labels[match(genes, gene)]
stopifnot(identical(panels$gene, genes), identical(frozen_labels$gene, genes))
target_regions <- frozen_labels$actual_region

# ---- Verify old-minus-young direction and classify peaks ----

classify_peak <- function(p_value, log_fc) {
  fcase(
    p_value < p_cutoff & log_fc > log_fc_cutoff, "Up",
    p_value < p_cutoff & log_fc < -log_fc_cutoff, "Down",
    default = "Stable"
  )
}

read_celltype_peaks <- function(statistics, celltype) {
  coordinate <- strcapture("^([^:]+):([0-9.eE+]+)-([0-9.eE+]+)$", statistics$Region,
                          list(chromosome = character(), start = numeric(), end = numeric()))
  stopifnot(!anyNA(coordinate), all(coordinate$start >= 0),
            all(coordinate$start == round(coordinate$start)),
            all(coordinate$end - coordinate$start == 1000),
            all(is.finite(statistics$logFC)),
            all(is.finite(statistics$PValue) & between(statistics$PValue, 0, 1)))
  region <- sprintf("%s:%.0f-%.0f", coordinate$chromosome, coordinate$start, coordinate$end)
  stopifnot(!anyDuplicated(region))

  sample_columns <- setdiff(names(statistics), stat_columns)
  sample_condition <- condition[match(sample_columns, condition$label), , drop = FALSE]
  stopifnot(!anyNA(sample_condition$age_group),
            all(sample_condition$tissue_cellType == celltype))
  old_columns <- sample_columns[sample_condition$age_group == "Old"]
  young_columns <- sample_columns[sample_condition$age_group == "Young"]
  stopifnot(length(old_columns) > 0L, length(young_columns) > 0L)
  change <- rowMeans(as.matrix(statistics[, old_columns, drop = FALSE])) -
    rowMeans(as.matrix(statistics[, young_columns, drop = FALSE]))
  informative <- which(is.finite(change) & change != 0 & statistics$logFC != 0)
  sign_agreement <- sum(sign(change[informative]) == sign(statistics$logFC[informative]))
  correlation_rows <- informative
  if (length(informative) > 5000L) {
    correlation_rows <- informative[round(seq(1, length(informative), length.out = 5000L))]
  }
  correlation <- suppressWarnings(cor(change[correlation_rows],
                                      statistics$logFC[correlation_rows], method = "spearman"))
  direction <- classify_peak(statistics$PValue, statistics$logFC)
  called <- which(direction != "Stable")
  targets <- which(region %chin% target_regions)

  list(
    calls = data.table(Region = region[called], direction = direction[called],
                       tissue_celltype = rep(celltype, length(called))),
    tss = data.table(Region = region[targets], logFC = statistics$logFC[targets],
                     PValue = statistics$PValue[targets], fdr = statistics$fdr[targets],
                     tissue_celltype = rep(celltype, length(targets))),
    qc = data.table(tissue_celltype = celltype, tested = length(region),
                    increased = sum(direction == "Up"), decreased = sum(direction == "Down"),
                    informative = length(informative), sign_agreement = sign_agreement,
                    spearman = correlation)
  )
}

celltype_results <- vector("list", length(peaks))
for (index in seq_along(peaks)) {
  celltype_results[[index]] <- read_celltype_peaks(peaks[[index]], names(peaks)[index])
  if (index %% 25L == 0L) message("Classified ", index, " of ", length(peaks), " cell types")
}
rm(peaks)
invisible(gc())

calls <- rbindlist(lapply(celltype_results, "[[", "calls"))
tss_stats <- rbindlist(lapply(celltype_results, "[[", "tss"))
celltype_qc <- rbindlist(lapply(celltype_results, "[[", "qc"))
rm(celltype_results)
direction_agreement <- celltype_qc[, sum(sign_agreement) / sum(informative)]
stopifnot(direction_agreement > 0.5, median(celltype_qc$spearman, na.rm = TRUE) > 0)

# ---- Rebuild the Figure 4a count grid ----

region_counts <- calls[, .(
  increased_num = sum(direction == "Up"),
  decreased_num = sum(direction == "Down"),
  increased_celltypes = paste(sort(tissue_celltype[direction == "Up"]), collapse = "/"),
  decreased_celltypes = paste(sort(tissue_celltype[direction == "Down"]), collapse = "/")
), by = Region]
plot_grid <- region_counts[, .(n = .N), by = .(decreased_num, increased_num)]
plot_grid[, log10_n := log10(n)]
setorder(plot_grid, decreased_num, increased_num)

frozen_counts <- fread(file.path(summary_dir, "common_diff_peak_region_counts_pvalue0p05_fc1p2.tsv"))
frozen_counts <- frozen_counts[, names(region_counts), with = FALSE]
setorder(region_counts, Region)
setorder(frozen_counts, Region)
frozen_grid <- fread(file.path(summary_dir, "common_diff_peak_plot_data_pvalue0p05_fc1p2.tsv"))
setorder(frozen_grid, decreased_num, increased_num)
stopifnot(nrow(region_counts) == 379549L, nrow(plot_grid) == 296L,
          isTRUE(all.equal(as.data.frame(region_counts), as.data.frame(frozen_counts))),
          isTRUE(all.equal(as.data.frame(plot_grid), as.data.frame(frozen_grid))))
label_check <- region_counts[match(target_regions, Region)]
stopifnot(identical(label_check$Region, target_regions),
          identical(label_check$decreased_num, frozen_labels$decreased_num),
          identical(label_check$increased_num, frozen_labels$increased_num))

# ---- Rebuild the seven tested-peak tables ----

read_tss_panel <- function(gene_name, tested_region, frozen_path) {
  frozen <- fread(frozen_path)
  stopifnot(nrow(frozen) == 195L, !anyDuplicated(frozen$tissue_celltype),
            !anyNA(frozen$category))
  requested <- frozen_labels[gene == gene_name, requested_region]
  if ("selected_region" %in% names(frozen)) {
    stopifnot(all(frozen$selected_region == tested_region))
  }
  observed <- tss_stats[Region == tested_region]
  stopifnot(!anyDuplicated(observed$tissue_celltype))
  picked <- match(frozen$tissue_celltype, observed$tissue_celltype)
  recomputed <- frozen[, .(tissue_celltype, tissue, category)]
  recomputed[, gene := gene_name]
  recomputed[, requested_region := requested]
  recomputed[, selected_region := tested_region]
  recomputed[, logFC := observed$logFC[picked]]
  recomputed[, PValue := observed$PValue[picked]]
  recomputed[, fdr := observed$fdr[picked]]
  recomputed[, peak_present := !is.na(picked)]
  recomputed[, pvalue_significant := peak_present & PValue < p_cutoff]
  recomputed[, minus_log10_PValue := -log10(PValue)]
  recomputed[, status := fifelse(peak_present, classify_peak(PValue, logFC), "Not_tested")]
  common_columns <- intersect(names(frozen), names(recomputed))
  expected <- panel_summary[gene == gene_name]
  stopifnot(nrow(expected) == 1L, sum(recomputed$peak_present) == expected$tested,
            sum(recomputed$pvalue_significant) == expected$red_outline,
            isTRUE(all.equal(as.data.frame(recomputed[, ..common_columns]),
                             as.data.frame(frozen[, ..common_columns]), tolerance = 1e-12)))
  recomputed
}

panel_tables <- Map(read_tss_panel, genes, target_regions, panels$stats_path)
names(panel_tables) <- genes
tss_plot_data <- rbindlist(panel_tables, use.names = TRUE)
panel_index <- merge(
  panels[, .(gene, tissues_top_to_bottom)],
  frozen_labels[, .(gene, requested_region, actual_region)],
  by = "gene", sort = FALSE
)
panel_index <- panel_index[match(genes, gene)]

# ---- Save tables and checks ----

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
fwrite(plot_grid, file.path(output_dir, "differential_peak_grid.tsv"), sep = "\t")
fwrite(region_counts, file.path(output_dir, "differential_peak_counts.tsv"), sep = "\t")
fwrite(frozen_labels, file.path(output_dir, "peak_labels.tsv"), sep = "\t")
fwrite(tss_plot_data, file.path(output_dir, "tss_peak_statistics.tsv"), sep = "\t")
fwrite(panel_index, file.path(output_dir, "tss_peak_panels.tsv"), sep = "\t")
fwrite(celltype_qc, file.path(output_dir, "differential_peak_celltype_qc.tsv"), sep = "\t")
checks <- rbind(
  data.table(panel = "Fig4a", tested = nrow(region_counts), significant = NA_integer_,
             result = "379549 regions and 296 count pairs match"),
  tss_plot_data[, .(tested = sum(peak_present), significant = sum(pvalue_significant),
                    result = "Full table matches"), by = .(panel = gene)]
)
fwrite(checks, validation_path, sep = "\t")
print(checks)
message("Validated old-minus-young direction, sign agreement = ", signif(direction_agreement, 4))
