#!/usr/bin/env bash
set -euo pipefail

usage() {
    printf '%s\n' \
        "Usage: $0 [--all|--pooled|--pooled-combined] CONTACTS_DIR METADATA C1_BED C2_BED CHROM_SIZES SOURCE_DIR RESULT_ROOT [WORKERS]" \
        "Use absolute paths. The pilot requires a new RESULT_ROOT." \
        "The cohort modes add tables and figures to an existing RESULT_ROOT." \
        "SOURCE_DIR is the new Contact archive directory with --pooled-combined, or a Cooler directory otherwise." \
        "Use results/singlecell_hic_upstream/single_cell_h3k9me3_cis under this project for RESULT_ROOT." \
        "Execution logs are written under the project logs/singlecell_hic_upstream/ directory."
}

if [[ ${1:-} == --help ]]; then
    usage
    exit 0
fi
mode=pilot
default_workers=4
case ${1:-} in
    --all)
        mode=all
        default_workers=8
        shift
        ;;
    --pooled)
        mode=pooled
        shift
        ;;
    --pooled-combined)
        mode=pooled-combined
        default_workers=8
        shift
        ;;
esac
if [[ $# -lt 7 || $# -gt 8 ]]; then
    usage >&2
    exit 2
fi

contact_dir=$1
metadata=$2
c1_bed=$3
c2_bed=$4
chrom_sizes=$5
source_dir=$6
result_root=${7%/}
workers=${8:-$default_workers}
for path in "$contact_dir" "$metadata" "$c1_bed" "$c2_bed" "$chrom_sizes" "$source_dir" "$result_root"; do
    if [[ $path != /* ]]; then
        printf 'Path must be absolute: %s\n' "$path" >&2
        exit 2
    fi
done
for path in "$metadata" "$c1_bed" "$c2_bed" "$chrom_sizes"; do
    if [[ ! -r $path ]]; then
        printf 'Cannot read: %s\n' "$path" >&2
        exit 2
    fi
done
if [[ ! -d $contact_dir || ! -d $source_dir || ! $workers =~ ^[1-9][0-9]*$ ]]; then
    printf '%s\n' "Check the contact directory, source directory, and positive worker count." >&2
    exit 2
fi

# Resolve project and execution paths before creating any outputs.
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
project_root=$(cd -- "$script_dir/../../../.." && pwd)
result_root=$(realpath -m -- "$result_root")
case "$result_root" in
    "$project_root/code"|"$project_root/code/"*)
        printf 'RESULT_ROOT must be outside the project code directory: %s\n' "$result_root" >&2
        exit 2
        ;;
esac
log_dir="$project_root/logs/singlecell_hic_upstream/single_cell_h3k9me3_cis"
log_path="$log_dir/$(basename -- "$result_root")_${mode}.log"

# Enumerate the material published by each counting mode.
cohort_outputs=(
    tables/brain_region_cell_type_replicate_distance_counts.tsv
    tables/brain_region_cell_type_age_distance_effects.tsv
    tables/brain_region_cell_type_heatmap_values.tsv
    summary/H3K9me3_C1_C2_cis_aging_heatmap_cell_types.png
    summary/H3K9me3_C1_C2_cis_aging_heatmap_cell_types.pdf
)
if [[ $mode == pooled ]]; then
    cohort_outputs=(
        tables/cell_type_pooled_distance_counts.tsv
        tables/cell_type_pooled_age_distance_effects.tsv
        tables/cell_type_pooled_heatmap_values.tsv
        summary/H3K9me3_C1_C2_cis_aging_heatmap_pooled_cell_types.png
        summary/H3K9me3_C1_C2_cis_aging_heatmap_pooled_cell_types.pdf
    )
elif [[ $mode == pooled-combined ]]; then
    previous_pooled="$result_root/tables/cell_type_pooled_distance_counts.tsv"
    if [[ ! -r $previous_pooled ]]; then
        printf 'Cannot read validated pooled counts: %s\n' "$previous_pooled" >&2
        exit 2
    fi
    cohort_outputs=(
        tables/cell_type_pooled_combined_distance_counts.tsv
        tables/cell_type_pooled_combined_age_distance_effects.tsv
        tables/cell_type_pooled_combined_heatmap_values.tsv
        summary/H3K9me3_C1_C2_cis_aging_heatmap_pooled_combined_cell_types.png
        summary/H3K9me3_C1_C2_cis_aging_heatmap_pooled_combined_cell_types.pdf
    )
fi
if [[ $mode != pilot ]]; then
    if [[ ! -d $result_root/tables || ! -w $result_root/tables ||
          ! -d $result_root/summary || ! -w $result_root/summary ]]; then
        printf 'Missing or unwritable tables/ or summary/ in %s\n' "$result_root" >&2
        exit 2
    fi
    exec 9<"$result_root"
    if ! flock -n 9; then
        printf 'Another cohort run is using %s\n' "$result_root" >&2
        exit 2
    fi
    for path in "${cohort_outputs[@]}"; do
        if [[ -e "$result_root/$path" || -L "$result_root/$path" ]]; then
            printf 'Result already exists: %s/%s\n' "$result_root" "$path" >&2
            exit 2
        fi
    done
elif [[ ! -w $(dirname "$result_root") || -e $result_root || -L $result_root ]]; then
    printf 'Result root already exists or its parent is not writable: %s\n' "$result_root" >&2
    exit 2
fi

# Check the remote R and Python environments.
r_bin=/usr/local/bin/R
export R_LIBS_USER=/storage/zhangyanxiaoLab/suzhuojie/R/x86_64-pc-linux-gnu-library/4.2/
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python_bin=/storage/zhangyanxiaoLab/suzhuojie/miniconda3/envs/cooltools/bin/python
if [[ ! -x $r_bin || ! -d $R_LIBS_USER || ! -x $python_bin ]]; then
    printf '%s\n' "Required remote R, R package library, or Python is unavailable." >&2
    exit 2
fi

# Keep temporary work files and execution logs outside the code tree.
scratch_root=$(realpath -m -- "${TMPDIR:-/tmp}")
case "$scratch_root" in
    "$project_root/code"|"$project_root/code/"*) scratch_root=/tmp ;;
esac
mkdir -p -- "$log_dir"
exec > >(tee -a "$log_path") 2>&1
scratch=$(mktemp -d "$scratch_root/aging_h3k9me3_cis.XXXXXX")
counts="$scratch/counts.tsv"
stage=
published=()
cleanup() {
    local status=$?
    if (( status != 0 )); then
        for path in "${published[@]}"; do
            mv -- "$result_root/$path" "$stage/$path"
        done
        if [[ $mode != pilot && -s $counts ]]; then
            printf 'Retained completed counts for recovery: %s\n' "$scratch" >&2
            if [[ -n $stage ]]; then
                printf 'Retained staged results for recovery: %s\n' "$stage" >&2
            fi
            return
        fi
    fi
    rm -rf -- "$scratch"
    if [[ -n $stage ]]; then
        rm -rf -- "$stage"
    fi
}
trap cleanup EXIT
printf 'Scratch for this execution: %s\n' "$scratch"

prepare_args=("$contact_dir" "$metadata" "$c1_bed" "$c2_bed" "$chrom_sizes" inclusive "$scratch")
if [[ $mode == pooled ]]; then
    prepare_args+=(pooled)
elif [[ $mode == pooled-combined ]]; then
    prepare_args+=(pooled-archives)
fi
"$r_bin" --vanilla --slave -f "$script_dir/01_prepare_inputs.R" --args "${prepare_args[@]}"

count_input=(
    --cells "$scratch/candidate_cells.tsv"
    --bins "$scratch/bins.tsv"
)
if [[ $mode == pooled-combined ]]; then
    distance_width=pooled-combined
    "$python_bin" -u "$script_dir/02_count_cis_contacts.py" \
        --cells "$scratch/archive_metadata.tsv" --bins "$scratch/bins.tsv" --pooled-archives \
        --archive-root "$source_dir" --existing-pooled-counts "$previous_pooled" \
        --workers "$workers" --output "$counts"
elif [[ $mode == pooled ]]; then
    distance_width=pooled
    "$python_bin" -u "$script_dir/02_count_cis_contacts.py" \
        --cells "$scratch/pooled_sources.tsv" --bins "$scratch/bins.tsv" --pooled \
        --mcool-root "$source_dir" --workers "$workers" --output "$counts"
elif [[ $mode == all ]]; then
    count_scope=(--all)
    distance_width=auto
    "$python_bin" -u "$script_dir/02_count_cis_contacts.py" "${count_input[@]}" \
        "${count_scope[@]}" --workers "$workers" --output "$counts"
else
    candidate_count=$(awk -F '\t' '
        NR == 1 { for (i = 1; i <= NF; i++) if ($i == "candidate_rank") column = i; next }
        column && $column + 0 > maximum { maximum = $column + 0 }
        END { if (maximum > 0) print maximum; else exit 1 }
    ' "$scratch/candidate_cells.tsv")
    selected_rank=
    for (( rank = 1; rank <= candidate_count; rank++ )); do
        if "$python_bin" -u "$script_dir/02_count_cis_contacts.py" "${count_input[@]}" \
            --rank "$rank" --workers "$workers" --output "$counts"; then
            selected_rank=$rank
            break
        else
            status=$?
            if (( status != 3 )); then
                exit "$status"
            fi
        fi
        if (( rank == 1 )); then
            mv -- "$counts" "$scratch/fallback_counts.tsv"
        else
            rm -- "$counts"
        fi
    done

    distance_width=10000
    if [[ -z $selected_rank ]]; then
        printf '%s\n' "No candidate met the 10 kb coverage threshold. Evaluating the highest-ranked candidate at 1 Mb."
        selected_rank=1
        counts="$scratch/fallback_counts.tsv"
        distance_width=1000000
    fi
    count_scope=(--rank "$selected_rank")
fi

if [[ $mode == pilot || $mode == all ]]; then
    "$python_bin" -u "$script_dir/02_count_cis_contacts.py" "${count_input[@]}" \
        "${count_scope[@]}" --check-existing-counts "$counts" --mcool-root "$source_dir"
fi
stage=$(mktemp -d "$(dirname "$result_root")/.single_cell_h3k9me3_cis.XXXXXX")
printf 'Staging result tables and figures: %s\n' "$stage"
"$r_bin" --vanilla --slave -f "$script_dir/03_summarize_plot.R" --args \
    "$counts" "$stage" "$distance_width"
if [[ $mode != pilot ]]; then
    for path in "${cohort_outputs[@]}"; do
        if [[ ! -s "$stage/$path" ]]; then
            printf 'Missing staged result: %s/%s\n' "$stage" "$path" >&2
            exit 1
        fi
    done
    for path in "${cohort_outputs[@]}"; do
        mv -T -n -- "$stage/$path" "$result_root/$path"
        if [[ -e "$stage/$path" ]]; then
            printf 'Result appeared before publication: %s/%s\n' "$result_root" "$path" >&2
            exit 1
        fi
        published+=("$path")
    done
    printf 'Published %s tables and summary to %s\n' "$mode" "$result_root"
else
    mv -T -n -- "$stage" "$result_root"
    if [[ -d $stage ]]; then
        printf 'Result root appeared before publication: %s\n' "$result_root" >&2
        exit 1
    fi
    stage=
    printf 'Published pilot tables and summary to %s\n' "$result_root"
fi
