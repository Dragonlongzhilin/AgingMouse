#!/usr/bin/env bash
set -euo pipefail

usage() {
    printf 'Usage: %s OLD_CELL_CONTACTS METADATA C1_BED C2_BED MM10_SIZES MCOOL_DIR ARCHIVE_DIR\n' "$0"
    printf '%s\n' \
        'Results and logs are written under the project results/singlecell_hic_upstream/ and logs/singlecell_hic_upstream/ directories.'
}

if [[ ${1:-} == --help ]]; then
    usage
    exit 0
fi
if [[ $# -ne 7 ]]; then
    usage >&2
    exit 2
fi
for path in "$@"; do
    if [[ $path != /* || ! -r $path ]]; then
        printf 'Expected a readable absolute input path: %s\n' "$path" >&2
        exit 2
    fi
done

contact_dir=$1
metadata=$2
c1_bed=$3
c2_bed=$4
chrom_sizes=$5
mcool_dir=$6
archive_dir=$7
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
upstream_dir=$(cd -- "$script_dir/.." && pwd)
project_root=$(cd -- "$upstream_dir/../../.." && pwd)
cis_code="$upstream_dir/single_cell_h3k9me3_cis"
result_root="$project_root/results/singlecell_hic_upstream/single_cell_h3k9me3_trans"
log_dir="$project_root/logs/singlecell_hic_upstream/single_cell_h3k9me3_trans"
r_bin=/usr/local/bin/R
python_bin=/storage/zhangyanxiaoLab/suzhuojie/miniconda3/envs/cooltools/bin/python
export R_LIBS_USER=/storage/zhangyanxiaoLab/suzhuojie/R/x86_64-pc-linux-gnu-library/4.2/
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export R_DATATABLE_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1

if [[ ! -x $r_bin || ! -x $python_bin || ! -d $R_LIBS_USER ]]; then
    printf 'Required remote R, Python or R package library is unavailable.\n' >&2
    exit 2
fi
for source in "$cis_code"/{01_prepare_inputs.R,02_count_cis_contacts.py} \
              "$script_dir"/{01_count_pooled_trans_contacts.py,02_summarize_plot.R}; do
    if [[ ! -r $source ]]; then
        printf 'Missing pipeline script: %s\n' "$source" >&2
        exit 2
    fi
done

# Keep the upstream run lock while preparing and publishing its results.
exec 9<"$upstream_dir"
if ! flock -n 9; then
    printf 'Another run is using %s\n' "$upstream_dir" >&2
    exit 1
fi
if [[ -e $result_root || -L $result_root ]]; then
    printf 'Result directory already exists: %s\n' "$result_root" >&2
    exit 2
fi
mkdir -p -- "$log_dir" "$(dirname -- "$result_root")"

run_trans() (
    set -euo pipefail
    cd -- "$project_root"
    printf 'Started pooled trans: %s\n' "$(date --iso-8601=seconds)"
    printf 'Remote working directory: %s\n' "$project_root"
    printf 'Source Cooler directory: %s\nSupplement archive directory: %s\n' "$mcool_dir" "$archive_dir"

    # A custom TMPDIR can be used anywhere outside the project code tree.
    scratch_root=$(realpath -m -- "${TMPDIR:-/tmp}")
    case "$scratch_root" in
        "$project_root/code"|"$project_root/code/"*) scratch_root=/tmp ;;
    esac
    scratch=$(mktemp -d "$scratch_root/singlecell_h3k9me3_trans.XXXXXX")
    counts="$scratch/pooled_counts.tsv"
    stage=
    cleanup() {
        local status=$?
        if (( status != 0 )) && [[ -s $counts ]]; then
            printf 'Retained completed counts for recovery: %s\n' "$scratch" >&2
            if [[ -n $stage && -d $stage ]]; then
                printf 'Retained incomplete output staging: %s\n' "$stage" >&2
            fi
            return
        fi
        rm -rf -- "$scratch"
        if [[ -n $stage && -d $stage ]]; then
            rm -rf -- "$stage"
        fi
    }
    trap cleanup EXIT
    printf 'Temporary workspace: %s\n' "$scratch"
    mkdir -- "$scratch/coolers" "$scratch/archives"

    "$r_bin" --vanilla --slave -f "$cis_code/01_prepare_inputs.R" --args \
        "$contact_dir" "$metadata" "$c1_bed" "$c2_bed" "$chrom_sizes" inclusive "$scratch/coolers" pooled
    "$r_bin" --vanilla --slave -f "$cis_code/01_prepare_inputs.R" --args \
        "$contact_dir" "$metadata" "$c1_bed" "$c2_bed" "$chrom_sizes" inclusive "$scratch/archives" pooled-archives
    cmp -- "$scratch/coolers/bins.tsv" "$scratch/archives/bins.tsv"

    "$python_bin" -u "$script_dir/01_count_pooled_trans_contacts.py" \
        --cis-counter "$cis_code/02_count_cis_contacts.py" --bins "$scratch/coolers/bins.tsv" \
        --cooler-sources "$scratch/coolers/pooled_sources.tsv" \
        --archive-metadata "$scratch/archives/archive_metadata.tsv" \
        --mcool-root "$mcool_dir" --archive-root "$archive_dir" \
        --cooler-workers 4 --archive-workers 8 --output "$counts"

    stage=$(mktemp -d "$(dirname -- "$result_root")/.single_cell_h3k9me3_trans.XXXXXX")
    printf 'Staging result tables and figures: %s\n' "$stage"
    "$r_bin" --vanilla --slave -f "$script_dir/02_summarize_plot.R" --args "$counts" "$stage"

    counts_table="$stage/tables/cell_type_pooled_trans_counts.tsv"
    effects_table="$stage/tables/cell_type_pooled_trans_heatmap_values.tsv"
    figure_base="$stage/summary/H3K9me3_C1_C2_trans_aging_heatmap_pooled_cell_types"
    for result in "$counts_table" "$effects_table" "$figure_base.png" "$figure_base.pdf"; do
        test -s "$result"
    done
    test "$(wc -l < "$counts_table")" -eq 277
    test "$(wc -l < "$effects_table")" -eq 139
    test "$(find "$stage" -type f | wc -l)" -eq 4

    mv -T -n -- "$stage" "$result_root"
    if [[ -d $stage ]]; then
        printf 'Result directory appeared before publication: %s\n' "$result_root" >&2
        exit 1
    fi
    stage=
    printf 'Published result: %s\n' "$result_root"
    printf 'Completed pooled trans: %s\n' "$(date --iso-8601=seconds)"
)

run_trans 2>&1 | tee -a "$log_dir/pooled_trans.log"
