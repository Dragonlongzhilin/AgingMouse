#' @description Read, filter, and annotate H3K4me3 peak calls for the peak-context panels.
suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(IRanges)
})

#### ---- Input paths and genomic context settings ---- ####
peak_project <- "/storage/zhangyanxiaoLab/suzhuojie/projects/pairedtag_27ac_4me1"
peak_task <- "cryptic_transcription/top30/peak_context/top30_h3k4me3_peak_state_genomic_region_proportions"
peak_metadata <- file.path(peak_project, "data", peak_task, "metadata")
peak_calls_path <- paste0(
  "/storage/zhangyanxiaoLab/longzhilin/Projects/AgingMouse/PairedTag/3.histoneLevel/",
  "H3K4me3/peak/mergePeak_zhuojie/differentialPeakAnalysis/diffPeak.list.rds"
)
peak_annotation_path <- file.path(
  peak_project, "result/cryptic_transcription/runs/top30_depth_rank_upstream_fixed_20260823",
  "30_top30_h3k4me3_rawp_up_peak_genomic_context/00_input_and_qc",
  "mm10_genomic_context_annotation_objects.rds"
)
canonical_chromosomes <- paste0("chr", c(1:19, "X", "Y"))
genomic_context_levels <- c("TSS", "Gene body", "Intergenic")

#### ---- Read, filter, and annotate the peak calls ---- ####
prepare_up_peaks <- function(celltypes, p_cutoff, fold_change_cutoff) {
  raw <- readRDS(peak_calls_path)
  annotation <- readRDS(peak_annotation_path)
  stopifnot(!anyDuplicated(celltypes), all(celltypes %in% names(raw)))

  rbindlist(lapply(celltypes, function(celltype) {
    calls <- as.data.table(raw[[celltype]])
    coordinates <- tstrsplit(as.character(calls$Region), "[:-]", perl = TRUE)
    peaks <- data.table(
      chrom = coordinates[[1L]],
      start = as.integer(coordinates[[2L]]),
      end = as.integer(coordinates[[3L]]),
      pvalue = calls$PValue,
      log2_fold_change = calls$logFC,
      fdr = calls$fdr
    )
    peaks <- peaks[
      chrom %chin% canonical_chromosomes & !is.na(start) & !is.na(end) &
        start >= 1L & end > start
    ]
    key_columns <- c("chrom", "start", "end")
    if (anyDuplicated(peaks, by = key_columns)) {
      duplicates <- peaks[duplicated(peaks, by = key_columns) |
                           duplicated(peaks, by = key_columns, fromLast = TRUE)]
      agreement <- duplicates[, .(
        agree = uniqueN(pvalue) == 1L && uniqueN(log2_fold_change) == 1L && uniqueN(fdr) == 1L
      ), by = key_columns]
      stopifnot(all(agreement$agree))
    }
    peaks <- unique(peaks, by = key_columns)[
      is.finite(pvalue) & pvalue >= 0 & pvalue < p_cutoff &
        is.finite(log2_fold_change) & log2_fold_change > fold_change_cutoff
    ]
    midpoint <- as.integer(floor((as.numeric(peaks$start) + peaks$end) / 2))
    points <- GRanges(peaks$chrom, IRanges(start = midpoint, width = 1L))
    in_tss <- countOverlaps(points, annotation$tss_1kb_union, ignore.strand = TRUE) > 0L
    in_gene <- countOverlaps(points, annotation$gene_union, ignore.strand = TRUE) > 0L
    peaks[, context := fifelse(in_tss, "TSS", fifelse(in_gene, "Gene body", "Intergenic"))]
    peaks[, celltype := celltype]
    peaks[, .(celltype, chrom, start, end, context, pvalue, log2_fold_change)]
  }))
}

#### ---- Read the final reference table from a log ---- ####
read_last_log_table <- function(path, marker) {
  lines <- readLines(path, warn = FALSE)
  marker_line <- tail(which(lines == marker), 1L)
  stopifnot(length(marker_line) == 1L)
  first <- marker_line + 1L
  last <- which(seq_along(lines) > first & !grepl("\t", lines))[1L] - 1L
  stopifnot(!is.na(last), last > first)
  fread(text = paste(lines[first:last], collapse = "\n"), sep = "\t")
}
