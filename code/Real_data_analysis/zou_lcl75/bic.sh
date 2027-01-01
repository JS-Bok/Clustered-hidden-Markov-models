#!/usr/bin/env bash
# The two-mark run fits its own HMMs. All batches have separate output and logs.
set -euo pipefail
cd -- "$(dirname -- "$0")/../../.."
here=code/Real_data_analysis/zou_lcl75
log=logs/zou_lcl75_bic.log
runner=(python3 -u -B "$here/bic_queue.py")
usage() {
  echo "Usage: bash $here/bic.sh {status|check|switch|start|stop}" >&2
  echo "       bash $here/bic.sh {chmm|chmm-refit} {status|check|start|stop}" >&2
  echo "       bash $here/bic.sh two-marks {status|check|switch|start|stop}" >&2
  echo "       bash $here/bic.sh init {status|check|start|after-two-marks|stop}" >&2
  echo "       bash $here/bic.sh {method2|method2-101-112} {status|check|start|stop}" >&2
  exit 2
}
if [[ $# -gt 0 && ( $1 == method2 || $1 == method2-101-112 ) ]]; then
  runner+=("$1")
  log=logs/zou_lcl75_method2.log
  if [[ $1 == method2-101-112 ]]; then log=logs/zou_lcl75_method2_101_112.log; fi
  shift
  [[ $# == 1 && $1 != switch ]] || usage
elif [[ $# -gt 0 && $1 == init ]]; then
  runner+=("$1")
  log=logs/zou_lcl75_init.log
  shift
  [[ $# == 1 && $1 != switch ]] || usage
elif [[ $# -gt 0 && $1 == two-marks ]]; then
  runner+=("$1")
  log=logs/zou_lcl75_ac_me1.log
  shift
elif [[ $# -gt 0 && ( $1 == chmm || $1 == chmm-refit ) ]]; then
  runner+=("$1")
  log=logs/zou_lcl75_chmm_bic.log
  if [[ $1 == chmm-refit ]]; then log=logs/zou_lcl75_chmm_bic_n10_e6.log; fi
  shift
  [[ $# == 1 && $1 != switch ]] || usage
fi
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
# The native chromosome loop explicitly requests a team of 22.
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_THREAD_LIMIT=22
[[ $# == 1 ]] || usage
[[ $1 != after-two-marks || ${runner[-1]} == init ]] || usage
case "$1" in
  status|check|stop) exec "${runner[@]}" "$1" ;;
  start|switch|after-two-marks)
    mkdir -p logs
    nohup "${runner[@]}" "$1" >> "$log" 2>&1 </dev/null &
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
  *) usage ;;
esac
