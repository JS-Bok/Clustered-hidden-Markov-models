#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/../../.."
scripts=code/Real_data_analysis/epiatlas_cll
data=data/epiatlas_cll13
out=results/epiatlas_cll13
action=${1:-fit}
if (( $# )); then shift; fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
case "$action" in
  download)
    if (( $# )); then echo "Usage: run.sh download" >&2; exit 2; fi
    mkdir -p "$data"
    exec flock -n -E 73 -F "$data/.download.lock" Rscript "$scripts/download.R"
    ;;
  init|fit)
    cores=${1:-8}
    if (( $# > 1 )) || [[ ! $cores =~ ^[1-9][0-9]*$ ]]; then echo "Usage: run.sh {init|fit} [cores]" >&2; exit 2; fi
    mkdir -p "$out"
    exec flock -n -E 73 -F "$out/.fit.lock" Rscript "$scripts/fit.R" "$action" "$cores"
    ;;
  *) echo "Usage: run.sh {download|init|fit} [cores]" >&2; exit 2 ;;
esac
