# Figure S8c | Reconstruct the two region groups from original H3K4me3 calls.
source("code/h3k4me3_peak_context/prepare_peak_data.R")

# Thresholds and frozen BED references ---------------------------------------
task <- "cryptic_transcription/liver_hep_up_pvalue_lt_0p01_log2fc_gt_1_four_signals"
reference_dir <- file.path(peak_project, "result", task, "01_regions")
output_dir <- "results/validation"
p_cutoff <- 0.01
fc_cutoff <- 1
pseudobulk_celltype <- "liver:Hepatocytes"
regions <- c(genebody = "Gene body", intergenic = "Intergenic")

# Classify peak midpoints after applying the original p-value and FC cutoffs.
peaks <- prepare_up_peaks(pseudobulk_celltype, p_cutoff, fc_cutoff)
peaks[, start := start - 1L]
peaks[, peak_id := paste("liver_Hepatocytes", chrom, start, end, sep = "_")]
stopifnot(!anyDuplicated(peaks$peak_id))

# Compare independently selected coordinates and reproduce the matrix input order.
for (group in names(regions)) {
  file_name <- paste0("liver_Hepatocytes.", group, "_up.bed")
  reference <- fread(file.path(reference_dir, file_name), header = FALSE)
  stopifnot(ncol(reference) == 6L, !anyDuplicated(reference$V4))
  chosen <- peaks[context == regions[[group]]]
  stopifnot(setequal(chosen$peak_id, reference$V4))
  chosen <- chosen[match(reference$V4, peak_id)]
  stopifnot(identical(chosen$chrom, reference$V1), identical(chosen$start, reference$V2),
            identical(chosen$end, reference$V3), all(reference$V5 == 0),
            all(reference$V6 == "+"))
  reconstructed <- chosen[, .(chrom, start, end, peak_id, score = 0L, strand = "+")]
  output <- file.path(output_dir, file_name)
  fwrite(reconstructed, output, sep = "\t", col.names = FALSE)
  stopifnot(identical(unname(tools::md5sum(output)),
                      unname(tools::md5sum(file.path(reference_dir, file_name)))))
  cat(group, nrow(chosen), "peaks; BED exactly matches frozen input\n")
}
