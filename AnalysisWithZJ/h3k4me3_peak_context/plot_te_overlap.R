#' @description Plot paired TE overlap in intergenic and gene-body H3K4me3 peaks (Fig. S8e).
source("code/h3k4me3_peak_context/prepare_peak_data.R")
suppressPackageStartupMessages(library(ggplot2))

#### ---- Inputs and thresholds ---- ####
metadata_path <- file.path(peak_metadata, "top100_celltypes_by_h3k4me3_depth.tsv")
te_path <- "/storage/zhangyanxiaoLab/suzhuojie/ref_data/TE_reference/mm10_TE_metadata_20250116.bed"
reference_log <- file.path(peak_project, "logs/cryptic_transcription/te_overlap",
                           "h3k4me3_up_inter_intra/top100_run.log")
output <- "results/figures/figureS8/figs8e"
overlap_path <- "results/validation/figs8e_te_overlap.tsv"
minimum_te_bp <- 250L
labels <- c("Intergenic", "Gene body")

#### ---- Measure union overlap without double-counting shared TE bases ---- ####
selection <- fread(metadata_path)[order(H3K4me3_depth_rank)]
stopifnot(nrow(selection) == 100L, !anyDuplicated(selection$tissue_cellType))
peaks <- prepare_up_peaks(selection$tissue_cellType, 0.05, log2(1.2))[context %chin% labels]
coordinates <- unique(peaks[, .(chrom, start, end)])
te <- fread(te_path, header = FALSE, select = 1:3, col.names = c("chrom", "start", "end"))
te <- te[chrom %chin% canonical_chromosomes & !is.na(start) & !is.na(end) & start >= 0 & end > start]
te_union <- reduce(GRanges(te$chrom, IRanges(start = te$start + 1L, end = te$end)), ignore.strand = TRUE)

peak_ranges <- GRanges(coordinates$chrom, IRanges(start = coordinates$start + 1L, end = coordinates$end))
hits <- findOverlaps(peak_ranges, te_union, ignore.strand = TRUE)
query <- queryHits(hits)
subject <- subjectHits(hits)
covered <- data.table(
  query = query,
  bp = pmin(end(peak_ranges)[query], end(te_union)[subject]) -
    pmax(start(peak_ranges)[query], start(te_union)[subject]) + 1L
)[, .(covered_bp = sum(bp)), by = query]
coordinates[, covered_bp := 0]
coordinates[covered$query, covered_bp := covered$covered_bp]
stopifnot(all(coordinates$covered_bp <= coordinates$end - coordinates$start))
peaks <- merge(peaks, coordinates, by = c("chrom", "start", "end"))

overlap <- peaks[, .(
  total_peak_n = .N,
  te_positive_n = sum(covered_bp >= minimum_te_bp),
  short_peak_n = sum(end - start < minimum_te_bp),
  exactly_250bp_n = sum(covered_bp == minimum_te_bp)
), by = .(celltype, context)]
overlap[, percentage := 100 * te_positive_n / total_peak_n]
reference <- read_last_log_table(reference_log, "TOP100_TE_OVERLAP_BY_CELLTYPE")
reference[, context := fifelse(context == "inter", "Intergenic", "Gene body")]
setnames(reference, "tissue_cellType", "celltype")
setorder(overlap, celltype, context)
setorder(reference, celltype, context)
fields <- names(overlap)
stopifnot(nrow(overlap) == 200L,
          isTRUE(all.equal(overlap[, ..fields], reference[, ..fields], tolerance = 1e-12)))

#### ---- Draw paired points, boxes, and medians ---- ####
pairs <- dcast(overlap, celltype ~ context, value.var = "percentage")
stopifnot(nrow(pairs) == 100L, all(pairs[["Intergenic"]] > pairs[["Gene body"]]))
set.seed(20261018)
pairs[, offset := runif(.N, -0.065, 0.065)]
overlap <- merge(overlap, pairs[, .(celltype, offset)], by = "celltype")
overlap[, x := match(context, labels)]
medians <- overlap[, .(median = median(percentage), x = unique(x)), by = context][order(x)]
stopifnot(identical(round(medians$median, 2), c(44.17, 25.05)))

figure <- ggplot(overlap, aes(x, percentage, group = context)) +
  geom_segment(data = pairs, aes(x = 1 + offset, xend = 2 + offset,
                                  y = Intergenic, yend = .data[["Gene body"]]),
               inherit.aes = FALSE, color = "#68707B", alpha = 0.18, linewidth = 0.35) +
  geom_boxplot(aes(fill = context), width = 0.43, alpha = 0.63, outlier.shape = NA,
               color = "#303640") +
  geom_point(aes(x = x + offset, color = context), size = 1.3, alpha = 0.65) +
  geom_text(data = medians, aes(x = x + 0.15, y = median + 10, label = sprintf("%.2f%%", median)),
            inherit.aes = FALSE, color = "#C52E25", hjust = 0, size = 3.3) +
  scale_fill_manual(values = c(Intergenic = "#5A91C8", "Gene body" = "#E3A05C")) +
  scale_color_manual(values = c(Intergenic = "#3373B1", "Gene body" = "#C4772F")) +
  scale_x_continuous(breaks = 1:2, labels = c("intergenic", "genebody"), limits = c(0.55, 2.65)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
  labs(title = "TE overlap in age-up\nH3K4me3 peaks", x = NULL, y = "TE-positive peaks (%)") +
  theme_classic(base_size = 11) +
  theme(legend.position = "none", aspect.ratio = 1.25, plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 32, hjust = 1))

#### ---- Save the overlap table and figure ---- ####
fwrite(overlap, overlap_path, sep = "\t")
ggsave(paste0(output, ".pdf"), figure, width = 3.6, height = 4.2, device = cairo_pdf, bg = "white")
ggsave(paste0(output, ".png"), figure, width = 3.6, height = 4.2, dpi = 300, bg = "white")
