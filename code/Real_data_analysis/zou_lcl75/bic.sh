#!/usr/bin/env bash
# Run from bash or zsh using "bash code/Real_data_analysis/zou_lcl75/bic.sh switch".
set -euo pipefail
cd -- "$(dirname -- "$0")/../../.."
here=code/Real_data_analysis/zou_lcl75
log=logs/zou_lcl75_bic.log
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
# The native chromosome loop explicitly requests a team of 22.
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_THREAD_LIMIT=22
if [[ $# != 1 ]]; then echo "Usage: bash $here/bic.sh {status|check|switch|start|stop}" >&2; exit 2; fi
case "$1" in
  status|check|stop) exec python3 -u -B "$here/bic_queue.py" "$1" ;;
  start|switch)
    mkdir -p logs
    nohup python3 -u -B "$here/bic_queue.py" "$1" >> "$log" 2>&1 </dev/null &
    pid=$!
    printf 'BIC %s submitted, PID %s. Follow: tail -F %s\n' "$1" "$pid" "$log"
    sleep 1
    if ! kill -0 "$pid" 2>/dev/null; then
      rc=0
      wait "$pid" || rc=$?
      tail -n 8 "$log"
      exit "$rc"
    fi
    ;;
  *) echo "Usage: bash $here/bic.sh {status|check|switch|start|stop}" >&2; exit 2 ;;
esac
