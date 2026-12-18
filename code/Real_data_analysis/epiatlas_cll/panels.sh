#!/usr/bin/env bash
# Run in Bash, also from zsh terminals. No scheduler or new R packages needed.
set -euo pipefail
cd -- "$(dirname -- "$0")/../../.."
scripts=code/Real_data_analysis/epiatlas_cll
driver="$scripts/panels.R"
panels=(PT37 PTR60 PTE96)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

usage() {
  echo "Usage: bash $scripts/panels.sh {status|check|stop-old|switch [cores]|start [cores]|recover [cores]|init PANEL|fit PANEL [cores]}" >&2
  echo "PANEL: PT37, PTR60, PTE96 or PAE69. Default 23 workers per fit." >&2
  echo "PAE69 only: bash $scripts/panels.sh {start PAE69 [cores]|check PAE69|status PAE69}" >&2
  exit 2
}
check_cores() {
  [[ $1 =~ ^([1-9]|1[0-9]|2[0-3])$ ]] || usage
}
queues() {
  python3 -B "$scripts/stop_batches.py" "$1"
}
check_inputs() {
  local cmd
  local -a required=(Rscript flock nohup)
  if [[ $driver == "$scripts/panels.R" ]]; then required+=(python3); fi
  for cmd in "${required[@]}"; do
    command -v "$cmd" >/dev/null || { echo "Missing $cmd" >&2; return 1; }
  done
  mkdir -p logs results
  Rscript "$driver" check
}
# A lock file persists after the job exits. Test the actual kernel lock.
busy() {
  local outcome=0
  [[ -e $1/.fit.lock ]] || return 1
  flock -n -E 73 "$1/.fit.lock" true || outcome=$?
  case $outcome in
    0) return 1 ;;
    73) return 0 ;;
    *) echo "Cannot check $1/.fit.lock" >&2; exit "$outcome" ;;
  esac
}
show_panel() {
  local tag=$1 out=$2 state phase m
  m=${tag//[!0-9]/}
  if [[ -s $out/summary.tsv ]]; then
    state=complete
  elif busy "$out"; then
    state=running
  elif [[ -e $out/run.key ]]; then
    state=stopped
  else
    state=not-started
  fi
  if [[ -s $out/summary.tsv ]]; then
    phase=summary.tsv
  elif [[ -s $out/lambda_path.tsv ]]; then
    phase="saved lambdas=$(awk 'END {print NR-1}' "$out/lambda_path.tsv")"
  elif [[ -s $out/HMM$m.rds ]]; then
    phase="HMM$m saved"
  elif [[ -s $out/initialization.rds ]]; then
    phase="initialization saved"
  else
    phase="no checkpoint"
  fi
  printf '%-7s %-12s %-23s %s\n' "$tag" "$state" "$phase" "$out"
}
start_panels() {
  local cores=$1 tag out logfile pid rc failed=0
  local -a pids=() started=()
  for tag in "${panels[@]}"; do
    out="results/epiatlas_cll13_$tag"
    logfile="logs/cll13_$tag.log"
    mkdir -p "$out"
    if [[ -s $out/summary.tsv ]] || busy "$out"; then
      show_panel "$tag" "$out"
      continue
    fi
    # -F retains the lock across exec. This also covers simultaneous starts.
    nohup flock -n -E 73 -F "$out/.fit.lock" Rscript "$driver" fit "$tag" "$cores" >> "$logfile" 2>&1 </dev/null &
    pid=$!
    pids+=("$pid")
    started+=("$tag")
    printf '%s submitted, PID %s, workers %s, log %s\n' "$tag" "$pid" "$cores" "$logfile"
  done
  if (( ${#pids[@]} )); then
    sleep 2
    for i in "${!pids[@]}"; do
      pid=${pids[i]}
      tag=${started[i]}
      out="results/epiatlas_cll13_$tag"
      if ! kill -0 "$pid" 2>/dev/null; then
        rc=0
        wait "$pid" || rc=$?
        if [[ ! -s $out/summary.tsv ]] && ! busy "$out"; then
          echo "$tag exited early (status $rc). See logs/cll13_$tag.log" >&2
          failed=1
        fi
      fi
      show_panel "$tag" "$out"
    done
  fi
  return "$failed"
}

# PAE69 is opt-in. Do not inspect or start any old queues, or validate other
# panels' checkpoints, when the user requests this one replacement job.
if [[ ${2:-} == PAE69 ]]; then
  driver="$scripts/pae69.R"
  panels=(PAE69)
  case "$1" in
    status)
      (( $# == 2 )) || usage
      show_panel PAE69 results/epiatlas_cll13_PAE69
      exit 0
      ;;
    check)
      (( $# == 2 )) || usage
      check_inputs
      exit 0
      ;;
    start)
      (( $# <= 3 )) || usage
      cores=${3:-23}
      check_cores "$cores"
      check_inputs
      start_panels "$cores"
      exit 0
      ;;
    init|fit) ;;  # Use the normal single-panel lock below.
    *) usage ;;
  esac
fi

case "${1:-}" in
  status)
    (( $# == 1 )) || usage
    queues status
    show_panel PAT61 results/epiatlas_cll13
    for tag in "${panels[@]}"; do show_panel "$tag" "results/epiatlas_cll13_$tag"; done
    show_panel PAE69 results/epiatlas_cll13_PAE69
    ps -ww -u "$(id -u)" -o pid,ppid,etime,args | awk '/--file=[^ ]*epiatlas_cll\/(panels|fit|pae69)\.R / && /--args fit /'
    ;;
  check)
    (( $# == 1 )) || usage
    check_inputs
    ;;
  stop-old)
    (( $# == 1 )) || usage
    queues stop-old
    ;;
  start|switch|recover)
    (( $# <= 2 )) || usage
    cores=${2:-23}
    check_cores "$cores"
    check_inputs
    if [[ $1 == switch ]]; then queues stop-old; fi
    if [[ $1 == recover ]]; then queues recover; fi
    queues idle
    start_panels "$cores"
    ;;
  init|fit)
    (( $# >= 2 && $# <= 3 )) || usage
    case $2 in PT37|PTR60|PTE96|PAE69) ;; *) usage ;; esac
    cores=${3:-23}
    check_cores "$cores"
    out="results/epiatlas_cll13_$2"
    mkdir -p "$out"
    exec flock -n -E 73 -F "$out/.fit.lock" Rscript "$driver" "$1" "$2" "$cores"
    ;;
  *) usage ;;
esac
