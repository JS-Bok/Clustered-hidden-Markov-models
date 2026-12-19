#!/usr/bin/env bash
# From the updated CHMMs repository:
#   bash code/Real_data_analysis/epiatlas_cll/ae69_pa30.sh start 23
#   bash code/Real_data_analysis/epiatlas_cll/ae69_pa30.sh status
# Repeat start to resume. Completed HMMs and lambda fits are reused by fit.R.
set -euo pipefail
cd -- "$(dirname -- "$0")/../../.."
scripts=code/Real_data_analysis/epiatlas_cll
driver="$scripts/ae69_pa30.R"
queue_lock=results/.cll13_AE69_PA30.lock
queue_log=logs/cll13_AE69_PA30.log
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

usage() {
  echo "Usage: bash $scripts/ae69_pa30.sh {check|start [1-23]|status}" >&2
  exit 2
}

# Test the kernel lock. A lock file left by a completed job is harmless.
busy() {
  local rc=0
  [[ -e $1 ]] || return 1
  flock -n -E 73 "$1" true || rc=$?
  case $rc in
    0) return 1 ;;
    73) return 0 ;;
    *) echo "Cannot check lock $1" >&2; exit "$rc" ;;
  esac
}

status() {
  local tag out state phase active=idle
  if busy "$queue_lock"; then active=running; fi
  printf 'AE69 -> PA30  %s  %s\n' "$active" "$queue_log"
  for tag in AE69 PA30; do
    out="results/epiatlas_cll13_$tag"
    if [[ -s $out/summary.tsv ]]; then state=complete
    elif busy "$out/.fit.lock"; then state=running
    elif [[ $active == running ]]; then state=queued
    elif [[ -e $out/run.key ]]; then state=stopped
    else state=not-started
    fi
    if [[ -s $out/summary.tsv ]]; then phase=summary.tsv
    elif [[ -s $out/lambda_path.tsv ]]; then phase="saved lambdas=$(awk 'END {print NR-1}' "$out/lambda_path.tsv")"
    elif [[ -s $out/HMM${tag:2}.rds ]]; then phase="HMM saved"
    elif [[ -s $out/initialization.rds ]]; then phase="initialization saved"
    else phase="no checkpoint"
    fi
    printf '%-5s %-12s %-22s %s\n' "$tag" "$state" "$phase" "$out"
  done
}

check() {
  local cmd
  for cmd in Rscript flock nohup; do
    command -v "$cmd" >/dev/null || { echo "Missing $cmd" >&2; return 1; }
  done
  Rscript "$driver" check
}

# One R process at a time. Do not inherit flock descriptors in R workers.
run_pair() {
  local cores=$1 tag out logfile rc
  for tag in AE69 PA30; do
    out="results/epiatlas_cll13_$tag"
    logfile="logs/cll13_$tag.log"
    mkdir -p "$out"
    printf '%s %s fit/resume, workers %s, log %s\n' "$(date -Is)" "$tag" "$cores" "$logfile"
    rc=0
    flock -n -E 73 -o "$out/.fit.lock" Rscript "$driver" fit "$tag" "$cores" >> "$logfile" 2>&1 || rc=$?
    if (( rc != 0 )) || [[ ! -s $out/summary.tsv ]]; then
      echo "$(date -Is) $tag failed or busy (exit $rc). Queue stopped. See $logfile" >&2
      exit 1
    fi
    echo "$(date -Is) $tag complete: $out/summary.tsv"
  done
}

(( $# )) || usage
case "$1" in
  status) (( $# == 1 )) || usage; status ;;
  check)  (( $# == 1 )) || usage; check ;;
  start|_run)
    (( $# <= 2 )) || usage
    cores=${2-23}
    [[ $cores =~ ^([1-9]|1[0-9]|2[0-3])$ ]] || usage
    if [[ $1 == _run ]]; then run_pair "$cores"; exit 0; fi
    mkdir -p logs results
    if busy "$queue_lock"; then status; exit 0; fi
    check
    if [[ -s results/epiatlas_cll13_AE69/summary.tsv && -s results/epiatlas_cll13_PA30/summary.tsv ]]; then
      status
      exit 0
    fi
    nohup flock -n -E 73 -o "$queue_lock" bash "$scripts/ae69_pa30.sh" _run "$cores" >> "$queue_log" 2>&1 </dev/null &
    pid=$!
    printf 'AE69 -> PA30 submitted, queue PID %s, workers %s, log %s\n' "$pid" "$cores" "$queue_log"
    sleep 2
    if ! kill -0 "$pid" 2>/dev/null; then
      rc=0
      wait "$pid" || rc=$?
      if (( rc != 0 )) && ! busy "$queue_lock"; then
        echo "Queue exited early (exit $rc). See $queue_log" >&2
        exit "$rc"
      fi
    fi
    status
    ;;
  *) usage ;;
esac
