#!/usr/bin/env bash
# Run with bash, also from a zsh login shell. The 22 threads are set explicitly
# inside the forward/backward kernel. Keep other libraries single-threaded.
set -euo pipefail
cd -- "$(dirname -- "$0")/../../.."
here=code/Real_data_analysis/zou_lcl75
dest=results/zou_lcl75
log=logs/zou_lcl75_switch.log
lock=$dest/.switch.lock
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=22 OMP_DYNAMIC=FALSE NUMEXPR_NUM_THREADS=1

stamp() { printf '%s %s\n' "$(date -Is)" "$*"; }
pte() { python3 -B "$here/pte96.py" "$1"; }
check_tools() {
  local cmd
  for cmd in python3 curl Rscript flock nohup; do
    command -v "$cmd" >/dev/null || { echo "Missing $cmd" >&2; exit 1; }
  done
  python3 -B -c 'import sys; assert sys.version_info >= (3,8), "Need Python >= 3.8"'
  python3 -B "$here/download.py" check
  pte check
}

# Probe the OS advisory lock, not the existence of the persistent lock file.
busy() {
  local rc=0
  [[ -e $1 ]] || return 1
  flock -n -E 73 "$1" true || rc=$?
  case "$rc" in
    0) return 1 ;;
    73) return 0 ;;
    *) echo "Cannot inspect $1" >&2; exit "$rc" ;;
  esac
}

status() {
  local m folder phase last
  pte status
  if busy "$lock"; then echo "Preparation active. See $log"; fi
  if [[ -e $log ]]; then tail -n 2 "$log"; fi
  for m in 85 100; do
    folder=$dest/M$m
    if [[ -s $folder/summary.tsv ]]; then
      phase=complete
    elif busy "$folder/.fit.lock"; then
      phase=running
    elif [[ -s $folder/run.key ]]; then
      phase=ready-or-stopped
    else
      phase=not-started
    fi
    printf 'M%s   %s   %s\n' "$m" "$phase" "$folder"
    if [[ -s $folder/summary.tsv ]]; then
      cat "$folder/summary.tsv"
    elif [[ -s $folder/lambda_iterations.tsv || -s $folder/hmm_iterations.tsv ]]; then
      last="$folder/hmm_iterations.tsv"
      [[ ! -s $folder/lambda_iterations.tsv ]] || last="$folder/lambda_iterations.tsv"
      printf 'Last checkpoint (%s)\n' "$(basename "$last")"
      head -n 1 "$last"
      tail -n 1 "$last"
    fi
  done
}

needed() {
  local m
  for m in 85 100; do
    if [[ ! -s $dest/M$m/summary.tsv ]] && ! busy "$dest/M$m/.fit.lock"; then return 0; fi
  done
  return 1
}

launch_both() {
  local m folder joblog bad=0
  local -a started=()
  for m in 85 100; do
    folder=$dest/M$m
    joblog="logs/zou_lcl75_M$m.log"
    if [[ -s $folder/summary.tsv ]] || busy "$folder/.fit.lock"; then
      stamp "M$m already running or complete. Skipping."
      continue
    fi
    # -F keeps the lock in this R process. Each fit has its own log and files.
    nohup flock -n -E 73 -F "$folder/.fit.lock" Rscript "$here/main.R" fit "$m" \
      >> "$joblog" 2>&1 </dev/null &
    stamp "M$m launched: PID $!, 22 OpenMP threads. Log $joblog"
    started+=("$m")
  done
  sleep 4
  for m in "${started[@]}"; do
    folder=$dest/M$m
    if [[ ! -s $folder/summary.tsv ]] && ! busy "$folder/.fit.lock"; then
      stamp "M$m exited early. Check logs/zou_lcl75_M$m.log"
      bad=1
    fi
  done
  return "$bad"
}

handover() {
  local mode=$1
  trap 'rc=$?; if ((rc)); then stamp "Stopped (exit $rc). Check the preceding messages before retrying."; fi' EXIT
  stamp "Begin $mode from $PWD"
  if [[ $mode != prepare ]] && ! needed; then
    stamp "Both fits already active or complete. No signals sent."
    return 0
  fi
  check_tools
  if [[ $mode == start ]]; then pte idle; fi
  # No PTE96 process is signalled until both inputs and the R build are ready.
  Rscript "$here/main.R" check
  python3 -u -B "$here/download.py"
  Rscript "$here/main.R" prepare
  if [[ $mode == prepare ]]; then
    stamp "Preparation complete. PTE96 untouched."
    return 0
  fi
  if ! needed; then stamp "No work left. No signals sent."; return 0; fi
  # Check the final log and lock paths before interrupting any existing work.
  local m
  for m in 85 100; do
    : >> "logs/zou_lcl75_M$m.log"
    : >> "$dest/M$m/.fit.lock"
  done
  if [[ $mode == switch ]]; then pte stop; else pte idle; fi
  launch_both
  stamp "Handover complete. Check the two fit logs for progress."
}

mkdir -p logs "$dest"
case "${1:-}" in
  status) status ;;
  check) check_tools; Rscript "$here/main.R" check ;;
  prepare|switch|start)
    [[ $# == 1 ]] || exit 2
    if busy "$lock"; then echo "Preparation already active. See $log"; exit 0; fi
    # -o: the preparation lock is held by flock only. The fits must not inherit it.
    nohup flock -n -E 73 -o "$lock" bash "$here/run.sh" _locked "$1" \
      >> "$log" 2>&1 </dev/null &
    pid=$!
    echo "Background $1 requested, PID $pid. Follow with: tail -F $log"
    sleep 1
    if ! kill -0 "$pid" 2>/dev/null; then
      rc=0
      wait "$pid" || rc=$?
      tail -n 8 "$log"
      exit "$rc"
    fi
    ;;
  _locked)
    [[ $# == 2 && $2 =~ ^(prepare|switch|start)$ ]] || exit 2
    busy "$lock" || { echo "Missing preparation lock"; exit 1; }
    handover "$2"
    ;;
  *) echo "Usage: bash $here/run.sh {check|prepare|switch|start|status}" >&2; exit 2 ;;
esac
