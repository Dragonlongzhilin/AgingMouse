#!/usr/bin/env bash
# Reproduce the cis, trans and equal-weight mean H3K9me3 contact heatmaps.
# Use Bash, flock, R 4.2.1, data.table, ComplexHeatmap, circlize and Cairo graphics.
# Read the frozen cis distance-layer and trans pooled count TSVs.
# Use the 10–40 Mb cis window. Run without arguments or pass --help.
# Write six source tables and two PDF/PNG figure pairs under results/singlecell_hic/.

set -euo pipefail

if [[ $# -eq 1 && $1 == --help ]]; then
    printf '%s\n' 'Run without arguments to reproduce the three H3K9me3 contact heatmaps from frozen counts.'
    exit 0
fi
if [[ $# -ne 0 ]]; then
    printf 'Usage: %s [--help]\n' "$0" >&2
    exit 2
fi

# ---- Remote inputs, software, and output paths ----

script_dir=$(cd -- "$(dirname -- "$0")" && pwd)
project=$(cd -- "$script_dir/../.." && pwd)
source_results="$(dirname "$project")/pairedtag_27ac_4me1/code/singlecell_HiC/result"
cis_distance_counts="$source_results/single_cell_h3k9me3_cis/tables/cell_type_pooled_combined_distance_counts.tsv"
trans_pooled_counts="$source_results/single_cell_h3k9me3_trans/tables/cell_type_pooled_trans_counts.tsv"
rscript=/usr/local/bin/Rscript

results_dir="$project/results"
output="$results_dir/singlecell_hic"
cis_stem=cell_type_pooled_combined_window
trans_stem=cell_type_pooled_trans
paired_stem=H3K9me3_C1_C2_cis_trans_aging_heatmap_cis_window_C1_C1_ascending
mean_stem=H3K9me3_C1_C2_cis_trans_mean_log2_effect_heatmap
order_name=cell_type_cis_window_c1_c1_order.tsv

export R_LIBS_USER=/storage/zhangyanxiaoLab/suzhuojie/R/x86_64-pc-linux-gnu-library/4.2/
export R_DATATABLE_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
[[ -x $rscript && -d $R_LIBS_USER && -s $cis_distance_counts && -s $trans_pooled_counts ]]

# ---- Prepare the staging directory ----

mkdir -p -- "$results_dir"
exec 9<"$results_dir"
flock 9
stage=$(mktemp -d -- "$results_dir/.singlecell_hic.XXXXXX")
trap 'rm -r -- "$stage"' EXIT
mkdir -- "$stage"/{cis,trans,paired,combined} "$stage/deliverables"
mkdir -- "$stage/deliverables"/{tables,figures}

# ---- Recompute age effects from the frozen contact counts ----

"$rscript" --vanilla "$script_dir/04_summarize_pooled_window.R" \
    "$cis_distance_counts" "$stage/cis"

IFS= read -r trans_header < "$trans_pooled_counts"
expected_header=$'cell_type\tage\tn_cells\tpair\ttrans_count\ttotal_trans_count\tproportion\tbin_size_bp'
if [[ $trans_header != "$expected_header" ]]; then
    printf 'Unexpected frozen trans count schema: %s\n' "$trans_pooled_counts" >&2
    exit 1
fi
# The trans summarizer computes proportion and bin size from its six raw fields.
cut -f1-6 -- "$trans_pooled_counts" > "$stage/trans_raw_counts.tsv"
"$rscript" --vanilla "$script_dir/upstream/single_cell_h3k9me3_trans/02_summarize_plot.R" \
    "$stage/trans_raw_counts.tsv" "$stage/trans"

# ---- Draw the two contact panels and their equal-weight mean ----

cis_prefix="$stage/cis/tables/$cis_stem"
trans_prefix="$stage/trans/tables/$trans_stem"
cis_effects="$cis_prefix"_heatmap_values.tsv
trans_effects="$trans_prefix"_heatmap_values.tsv
"$rscript" --vanilla "$script_dir/plot_cis_trans_heatmap.R" \
    "$cis_effects" "$trans_effects" "$stage/paired" cis-window-c1-c1

"$rscript" --vanilla "$script_dir/summarize_plot_combined_effects.R" \
    "$cis_prefix"_counts.tsv "$trans_prefix"_counts.tsv \
    "$cis_effects" "$trans_effects" "$stage/paired/tables/$order_name" "$stage/combined"

# ---- Save the source tables and two figure pairs ----

delivery="$stage/deliverables"
cp -- "$cis_prefix"_{counts,heatmap_values}.tsv \
    "$trans_prefix"_{counts,heatmap_values}.tsv \
    "$stage/paired/tables/$order_name" \
    "$stage/combined/mean_log2_effect/tables/cell_type_pooled_cis_trans_mean_log2_effects.tsv" \
    "$delivery/tables/"
cp -- "$stage/paired/summary/$paired_stem".{png,pdf} \
    "$stage/combined/mean_log2_effect/summary/$mean_stem".{png,pdf} \
    "$delivery/figures/"

if [[ -e $output ]]; then
    # Cairo PDF timestamps differ between otherwise identical reruns.
    diff -qr -x '*.pdf' -- "$output" "$delivery"
    test -s "$output/figures/$paired_stem.pdf"
    test -s "$output/figures/$mean_stem.pdf"
    printf 'Recomputed PNGs and tables match %s\n' "$output"
else
    mv -T -- "$delivery" "$output"
    printf 'Saved three heatmap panels and their source tables in %s\n' "$output"
fi
