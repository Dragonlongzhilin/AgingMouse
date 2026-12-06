#!/usr/bin/env bash
# Reproduce the manuscript panels using the prepared and frozen analysis inputs.
# Run without arguments. The panel sources and input paths are listed in
# provenance/figure_sources.tsv, provenance/singlecell_hic_sources.tsv and config/input_paths.tsv.
# Use Bash, R 4.2.1 and the ananse, cuttag and pytorch_env Python environments.
# Write figures, tables and validation records under results/ and run logs under logs/.

# ---- Set up the remote environment and logging ----

set -euo pipefail

project_root="$(cd "$(dirname "$0")/.." && pwd)"
cd "$project_root"

export R_LIBS_USER=/storage/zhangyanxiaoLab/suzhuojie/R/x86_64-pc-linux-gnu-library/4.2/
export PYTHONDONTWRITEBYTECODE=1
rscript=/usr/local/bin/Rscript
environments=/storage/zhangyanxiaoLab/suzhuojie/miniconda3/envs
mkdir -p logs

run() {
  local log_name=$1
  shift
  printf 'Running %s\n' "$log_name"
  "$@" 2>&1 | tee "logs/$log_name.log"
}

run_r() {
  local script=$1
  run "$(basename "$script" .R)" "$rscript" --vanilla "$script"
}

# ---- Draw the H3K27ac and RNA panels ----

run_r code/h3k27ac_peaks/prepare_peak_stats.R
run_r code/h3k27ac_peaks/plot_common_differential_peaks.R
run_r code/h3k27ac_peaks/plot_tss_peaks.R
run plot_tf_target_expression "$environments/ananse/bin/python" code/tf_target_expression/plot_tf_target_expression.py
run_r code/rna_featureplots/plot_gene_feature_umap.R

# ---- Draw the genomic context, ChromHMM and TE panels ----

run_r code/h3k4me3_peak_context/plot_peak_context.R
run_r code/h3k4me3_peak_context/prepare_liver_regions.R
run plot_liver_profiles "$environments/cuttag/bin/python" code/h3k4me3_peak_context/plot_liver_profiles.py
run_r code/h3k4me3_peak_context/plot_te_overlap.R
run_r code/h3k4me1_chromhmm_c1/plot_chromhmm_composition.R
run_r code/h3k4me1_chromhmm_c1/plot_c1_enrichment.R
run_r code/h3k4me1_chromhmm_c1/plot_te_enrichment.R

# ---- Draw the EpiAging-AT V5 performance and masking panels ----

run_r code/epiaging_performance/plot_test_performance.R
run_r code/epiaging_performance/plot_confusion_matrix.R
run prepare_masking_tables "$environments/pytorch_env/bin/python" code/epiaging_masking/prepare_masking_tables.py
run_r code/epiaging_masking/plot_masking_f1.R
run_r code/epiaging_masking/plot_probability_delta.R
run_r code/epiaging_masking/plot_selected_genes.R

# ---- Reproduce the single-cell H3K9me3 contact heatmaps ----

run singlecell_hic bash code/singlecell_hic/run_singlecell_hic.sh
