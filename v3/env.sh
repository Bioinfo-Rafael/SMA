#!/usr/bin/env bash
# Run from the project root on rafael.
set -euo pipefail
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2
export PYTHONHASHSEED=0 PYTHONUNBUFFERED=1 MPLBACKEND=Agg
export PYTHON=${PYTHON:-.venv-gpu/bin/python}
export SMA_RUN=${SMA_RUN:-$PWD/v3/results}
mkdir -p "$SMA_RUN"/{logs,tables,figures,full}
