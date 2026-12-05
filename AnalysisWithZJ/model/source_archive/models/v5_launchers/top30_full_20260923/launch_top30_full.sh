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
cd /storage/zhangyanxiaoLab/suzhuojie/projects/pairtag_model/code/models/v5_launchers/top30_full_20260923
exec /storage/zhangyanxiaoLab/suzhuojie/miniconda3/envs/pytorch_env/bin/python -B run_coordinator.py "$@"
