#!/usr/bin/env bash
set -eo pipefail
source /storage/zhangyanxiaoLab/suzhuojie/miniconda3/etc/profile.d/conda.sh
conda activate pytorch_env
set -u
export LD_LIBRARY_PATH="${CONDA_PREFIX}/lib${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
export OMP_NUM_THREADS=8
export MKL_NUM_THREADS=8
export OPENBLAS_NUM_THREADS=8
export PYTHONUNBUFFERED=1
cd /storage/zhangyanxiaoLab/suzhuojie/projects/pairtag_model/code/EpiAging_AT_v4
exec nice -n 15 python run_suite.py "$@"
