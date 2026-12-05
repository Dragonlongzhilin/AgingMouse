suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(7L, 8L) ||
    (length(args) == 8L && !args[8L] %in% c("pooled", "pooled-archives"))) {
  stop("Usage: 01_prepare_inputs.R CELLS_DIR METADATA C1_BED C2_BED CHROM_SIZES BED_END_MODE TEMP_DIR [pooled|pooled-archives]")
}
pooled <- identical(args[8L], "pooled")
pooled_archives <- identical(args[8L], "pooled-archives")
contact_root <- args[1]
metadata_path <- args[2]
bed_paths <- setNames(args[3:4], c("C1", "C2"))
sizes_path <- args[5]
bed_end_mode <- match.arg(args[6], c("auto", "inclusive", "exclusive"))
temp_dir <- args[7]
ages <- c("8wk", "18mo")
bin_width <- 10000L
analysis_chromosomes <- paste0("chr", seq_len(19L))

metadata_cols <- c("cell", "Age", "Region", "DissectionRegion", "Replicate", "CellType",
                   "AgingMajorType", "TotalCisContacts", "Plate", "Project")
metadata_header <- names(read_excel(metadata_path, n_max = 0L))
if (!all(metadata_cols %in% metadata_header)) {
  stop("Missing metadata fields: ", paste(setdiff(metadata_cols, metadata_header), collapse = ", "))
}
metadata_types <- ifelse(metadata_header %chin% metadata_cols, "text", "skip")
metadata_types[metadata_header == "TotalCisContacts"] <- "numeric"
metadata <- as.data.table(read_excel(metadata_path, col_types = metadata_types))
if (anyNA(metadata$cell) || anyDuplicated(metadata$cell)) {
  stop("Metadata cell identifiers must be complete and unique")
}

files <- sort(list.files(contact_root, pattern = "[.]3C[.]contact[.]tsv[.]gz$",
                         full.names = TRUE, recursive = TRUE))
if (length(files) == 0L || any(file.access(files, 4L) != 0L)) {
  stop("No contact files found or a contact file is unreadable")
}
source_groups <- basename(dirname(files))
valid_name <- grepl("[.](8wk|18mo)_GSM[0-9]+$", source_groups)
cell_suffix <- "[.]hisat3n_dna[.]all_reads[.]3C[.]contact[.]tsv[.]gz$"
if (any(!valid_name) || any(!grepl(cell_suffix, basename(files)))) {
  stop("Unexpected source archive group or cell contact filename")
}
cells <- data.table(file = files, cell = sub(cell_suffix, "", basename(files)),
                    source_age = sub("^.*[.](8wk|18mo)_GSM[0-9]+$", "\\1", source_groups),
                    source_type = sub("[.](8wk|18mo)_GSM[0-9]+$", "", source_groups))
if (anyDuplicated(cells$cell)) {
  stop("Contact files contain duplicate cell identifiers")
}
cells <- merge(cells, metadata, by = "cell", all.x = TRUE, sort = FALSE)
required <- c("Age", "Region", "DissectionRegion", "Replicate", "AgingMajorType",
              "TotalCisContacts", "Plate", "Project")
if (any(!complete.cases(cells[, ..required])) ||
    any(!is.finite(cells$TotalCisContacts) | cells$TotalCisContacts <= 0)) {
  stop("One or more contact files lack complete metadata or valid cis depth")
}
text_fields <- setdiff(required, "TotalCisContacts")
if (any(vapply(cells[, ..text_fields], function(x) any(!nzchar(trimws(x))), logical(1)))) {
  stop("Contact metadata contains empty identifiers")
}
type_key <- function(x) gsub("[^a-z0-9]+", "", tolower(x))
mismatch <- cells[source_age != Age | type_key(source_type) != type_key(AgingMajorType)]
if (nrow(mismatch)) {
  print(unique(mismatch[, .(source_age, Age, source_type, AgingMajorType, CellType)]))
  stop(nrow(mismatch), " contact files disagree with the source archive age or major cell type")
}
type_labels <- unique(cells[, .(source_type, AgingMajorType)])
if (anyDuplicated(type_labels$source_type) || anyDuplicated(type_labels$AgingMajorType)) {
  stop("Archive groups and AgingMajorType labels do not map one to one")
}
if (any(cells$Project != "aging")) {
  stop("Unexpected source project in matched contacts")
}
cat("Matched ", nrow(cells), " contact files in ", uniqueN(source_groups),
    " age-by-cell-type archive groups.\n", sep = "")
if (pooled_archives) {
  archive_metadata <- metadata[Age %chin% ages & Project == "aging" &
                                 !is.na(AgingMajorType) & nzchar(AgingMajorType),
                               .(cell, cell_type = AgingMajorType, age = Age)]
  if (!nrow(archive_metadata) || !setequal(archive_metadata$age, ages)) {
    stop("Expected valid 8wk and 18mo archive metadata")
  }
  cat("Nuclei in the 8wk/18mo metadata universe for archive matching: ",
      nrow(archive_metadata), "\n", sep = "")
  fwrite(archive_metadata, file.path(temp_dir, "archive_metadata.tsv"), sep = "\t")
} else if (pooled) {
  cells[, archive_group := basename(dirname(file))]
  archive_counts <- cells[, .(n_cells = .N), by = .(
    source_type, cell_type = AgingMajorType, age = Age, archive_group
  )]
  source_types <- unique(archive_counts[, .(source_type, cell_type)])
  if (!setequal(archive_counts$age, ages) || nrow(source_types) != 10L ||
      nrow(archive_counts) != 2L * nrow(source_types) ||
      anyDuplicated(archive_counts, by = c("source_type", "age"))) {
    stop("Expected one archive per age for each of the 10 cell types")
  }
  setorder(archive_counts, cell_type, age)
  cat("Nuclei and archive for each age-specific cell-type matrix:\n")
  print(archive_counts, nrows = nrow(archive_counts))
  fwrite(archive_counts[, .(source_type, cell_type, age, n_cells)],
         file.path(temp_dir, "pooled_sources.tsv"), sep = "\t")
} else {
  if (any(!grepl("^rep[0-9]+$", cells$Replicate))) {
    stop("Unexpected biological replicate label in matched contacts")
  }
  cells[, `:=`(region = Region, cell_type = AgingMajorType, age = Age, pool = Replicate)]
  plate_pool <- unique(cells[, .(region, age, Plate, pool)])
  if (anyDuplicated(plate_pool[, .(region, age, Plate)])) {
    print(plate_pool[duplicated(plate_pool, by = c("region", "age", "Plate"))])
    stop("A sequencing plate maps to more than one replicate pool within a region and age")
  }
  pool_metadata <- cells[, .(n_cells = .N, cis_depth = sum(TotalCisContacts)),
                         by = .(region, cell_type, age, pool)]
  candidates <- pool_metadata[, .(
    young_pools = sum(age == ages[1]), old_pools = sum(age == ages[2]),
    min_pool_cells = min(n_cells), min_pool_cis = min(cis_depth),
    young_cells = sum(n_cells[age == ages[1]]), old_cells = sum(n_cells[age == ages[2]])
  ), by = .(region, cell_type)]
  setorder(candidates, -min_pool_cells, -min_pool_cis, region, cell_type)
  eligible <- candidates[young_pools >= 2L & old_pools >= 2L]
  eligible[, candidate_rank := seq_len(.N)]
  if (nrow(eligible) == 0L) {
    stop("No region and cell type has at least two biological pools in both ages")
  }
  cat("Eligible region-by-cell-type groups: ", nrow(eligible), " / ", nrow(candidates),
      ". Ranked by smallest pool size, then cis depth.\n", sep = "")
  print(eligible[, .(candidate_rank, region, cell_type, young_pools, old_pools,
                     young_cells, old_cells, min_pool_cells)], nrows = nrow(eligible))
  cat("Observed and eligible brain regions by source cell type:\n")
  print(candidates[, .(observed_regions = .N,
                       eligible_regions = sum(young_pools >= 2L & old_pools >= 2L)),
                   by = cell_type][order(cell_type)])
  ineligible <- candidates[young_pools < 2L | old_pools < 2L,
                           .(region, cell_type, young_pools, old_pools)]
  if (nrow(ineligible) > 0L) {
    cat("Groups without two independent pools in both ages:\n")
    print(ineligible[order(cell_type, region)], nrows = nrow(ineligible))
  }
  cat("Biological pools and dissection labels for the highest-ranked group:\n")
  print(cells[region == eligible$region[1] & cell_type == eligible$cell_type[1],
              .(cells = .N, plates = uniqueN(Plate),
                dissection = paste(sort(unique(DissectionRegion)), collapse = ";")),
              by = .(age, pool)][order(factor(age, levels = ages), pool)])

  manifest <- merge(eligible[, .(region, cell_type, candidate_rank)],
                    cells[, .(file, cell, region, cell_type, age, pool, source_type)],
                    by = c("region", "cell_type"))
  setorder(manifest, candidate_rank, age, pool, cell)
  fwrite(manifest, file.path(temp_dir, "candidate_cells.tsv"), sep = "\t")
}

chrom_sizes <- fread(sizes_path, header = FALSE, col.names = c("chr", "length"))
if (anyDuplicated(chrom_sizes$chr) || any(!is.finite(chrom_sizes$length) |
                                         chrom_sizes$length <= 0 |
                                         chrom_sizes$length != floor(chrom_sizes$length)) ||
    !all(analysis_chromosomes %chin% chrom_sizes$chr)) {
  stop("Invalid mm10 chromosome sizes")
}
peaks <- rbindlist(lapply(names(bed_paths), function(label) {
  bed <- fread(bed_paths[[label]], header = FALSE, col.names = c("chr", "start", "end"))
  bed[, category := label]
  bed
}))
peaks <- merge(peaks, chrom_sizes, by = "chr", all.x = TRUE)
if (anyNA(peaks) || any(!is.finite(peaks$start) | !is.finite(peaks$end) |
                        peaks$start < 0 | peaks$start >= peaks$end | peaks$end > peaks$length |
                        peaks$start != floor(peaks$start) | peaks$end != floor(peaks$end))) {
  stop("BED contains invalid coordinates or chromosomes absent from the mm10 reference")
}
bins <- rbindlist(lapply(analysis_chromosomes, function(chromosome) {
  chrom_length <- chrom_sizes[chr == chromosome, length]
  starts <- seq.int(0, chrom_length - 1, by = bin_width)
  data.table(chr = chromosome, start = starts, end = pmin(starts + bin_width, chrom_length))
}))
peaks <- peaks[chr %chin% analysis_chromosomes]

annotate_bins <- function(inclusive_end) {
  maximum <- matrix(0L, nrow(bins), 2L, dimnames = list(NULL, names(bed_paths)))
  offsets <- setNames(match(analysis_chromosomes, bins$chr) - 1L, analysis_chromosomes)
  for (k in seq_len(nrow(peaks))) {
    peak <- peaks[k]
    end <- peak$end + as.integer(inclusive_end)
    if (end > peak$length) {
      stop("Adjusted BED endpoint exceeds chromosome length")
    }
    first <- peak$start %/% bin_width
    last <- (end - 1L) %/% bin_width
    rows <- seq.int(first, last) + offsets[[peak$chr]] + 1L
    overlap <- pmin(bins$end[rows], end) - pmax(bins$start[rows], peak$start)
    kind <- peak$category
    maximum[rows, kind] <- pmax(maximum[rows, kind], overlap)
  }

  label <- rep("Other", nrow(bins))
  label[maximum[, "C1"] > maximum[, "C2"]] <- "C1"
  label[maximum[, "C2"] > maximum[, "C1"]] <- "C2"
  label[maximum[, "C1"] == maximum[, "C2"] & maximum[, "C1"] > 0L] <- "Exclude"
  label
}

if (bed_end_mode == "auto") {
  exclusive <- annotate_bins(FALSE)
  inclusive <- annotate_bins(TRUE)
  n_changed <- sum(exclusive != inclusive)
  if (n_changed > 0L) {
    stop("BED endpoint interpretation changes ", n_changed,
         " bin labels. Verify source coordinate convention, then set BED end mode.")
  }
  bins[, category := exclusive]
  cat("Half-open BED versus inclusive end + 1 changes zero analysis bin labels.\n")
} else {
  bins[, category := annotate_bins(bed_end_mode == "inclusive")]
  cat("BED endpoint mode: ", bed_end_mode, ".\n", sep = "")
}
cat("10 kb mm10 bin assignment on chr1–chr19:\n")
print(bins[, .N, by = category][order(category)])
if (!all(names(bed_paths) %chin% bins$category) || !"Other" %chin% bins$category) {
  stop("One or more expected interval labels have no bins")
}

bins[, `:=`(start = as.integer(start), end = as.integer(end))]
fwrite(bins, file.path(temp_dir, "bins.tsv"), sep = "\t")
