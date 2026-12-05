#!/usr/bin/env bash
set -eo pipefail
source /storage/zhangyanxiaoLab/suzhuojie/miniconda3/etc/profile.d/conda.sh
conda activate pytorch_env
set -u
export LD_LIBRARY_PATH=/storage/zhangyanxiaoLab/suzhuojie/miniconda3/envs/pytorch_env/lib
export OMP_NUM_THREADS=8
export MKL_NUM_THREADS=8
export OPENBLAS_NUM_THREADS=8
export PYTHONUNBUFFERED=1
cd /storage/zhangyanxiaoLab/suzhuojie/projects/pairtag_model/code/models/EpiAging_AT_v5
run_root=/storage/zhangyanxiaoLab/suzhuojie/projects/pairtag_model/output/EpiAging_AT_v5/pilots/colon_Colonic_epithelial_cells/full_transformer_seed42_20260922
if [ -e "$run_root/manifest/execution.json" ]; then
    python -B -c 'from common import setup, check_execution; setup(); check_execution()'
else
    python -B -c 'from common import setup, initialize; setup(); initialize()'
fi
if [ -e "$run_root/cohort/split_validation.json" ]; then
    python -B -c 'from common import setup, check_execution; from prepare_v5_splits import validate_splits; setup(); check_execution(); print(validate_splits())'
else
    python -B prepare_v5_splits.py
fi
python -B train_full_transformer.py
python -B evaluate_full_transformer_test_once.py
python -B summarize_full_transformer_pilot.py
python -B plot_full_transformer_pilot.py
python -B validate_full_transformer_pilot.py
