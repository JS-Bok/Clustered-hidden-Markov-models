"""Linux only. Identify the two requested EpiATLAS launchers in this checkout."""
import os
from pathlib import Path
import signal
import sys
import time

ROOT = Path(__file__).resolve().parents[3]
BATCH = ROOT / "code/Real_data_analysis/epiatlas18"
TARGETS = {
    BATCH / "run.R": ("3", ROOT / "results/epiatlas18_all23"),
    BATCH / "run_patterns_queue.R": ("6", ROOT / "results/epiatlas_patterns_all23"),
}

# Use the same guarded process-tree and flock checks as the previous handover.
# Only its helpers are imported. Its main() would start a new batch.
sys.path.insert(0, str(BATCH))
from restart_3jobs import check_locks, freeze_tree, identity, send, still_running


def match_argv(args):
    files = [s[7:] for s in args if s.startswith("--file=")]
    if len(files) != 1 or "--args" not in args:
        return None
    script = (ROOT / files[0]).resolve()
    if script not in TARGETS:
        return None
    rest = args[args.index("--args") + 1:]
    locked = rest[:1] == ["--batch-locked"]
    if locked:
        rest = rest[1:]
    if rest != ["--jobs", TARGETS[script][0], "--cores", "8"]:
        return None
    return script, locked


def match_process(pid):
    proc = Path("/proc") / str(pid)
    try:
        if proc.stat().st_uid != os.getuid():
            return None
        stamp, state = identity(pid)
        if not stamp or state in ("X", "Z"):
            return None
        if (proc / "exe").resolve(strict=True).name != "R":
            return None
        if (proc / "cwd").resolve(strict=True) != ROOT:
            return None
        argv = os.fsdecode((proc / "cmdline").read_bytes()).rstrip("\0").split("\0")
        target = match_argv(argv)
        if target and identity(pid)[0] == stamp:
            return (stamp, *target)
    except (OSError, ValueError):
        pass
    return None


def scan():
    found = {}
    for entry in Path("/proc").iterdir():
        if entry.name.isdigit():
            pid = int(entry.name)
            match = match_process(pid)
            if match:
                found[pid] = match
    return found


def locked_result():
    for _, out in TARGETS.values():
        try:
            check_locks(out)
        except SystemExit as err:
            return str(err)
    return None


def stop(targets):
    frozen = {}
    try:
        # Freeze outer launchers before their --batch-locked children. Track PID
        # start times, ignore vanished PIDs, and never signal a reused PID.
        for pid, expected in sorted(targets.items(), key=lambda item: item[1][2]):
            if pid in frozen or match_process(pid) != expected:
                continue
            freeze_tree(pid, frozen, expected_start=expected[0])
            if match_process(pid) != expected:
                raise SystemExit(f"Launcher {pid} changed while pausing. Retry status.")
        for pid, stamp in reversed(list(frozen.items())):
            send(pid, stamp, signal.SIGTERM)
    finally:
        for pid, stamp in reversed(list(frozen.items())):
            send(pid, stamp, signal.SIGCONT)
    # Detached R socket workers exit when their masters disconnect. Do not kill
    # workers by name or by user: the separate CLL fits must remain untouched.
    until = time.monotonic() + 120
    while True:
        live = [pid for pid, stamp in frozen.items() if still_running(pid, stamp)]
        reason = locked_result()
        if not live and not reason:
            if scan():
                raise SystemExit("A target batch appeared during shutdown. Check status.")
            print("Both EpiATLAS queues are idle. Batch and sample locks are free.")
            return
        if time.monotonic() >= until:
            raise SystemExit(f"Still exiting: {live}. {reason or ''} No new panels started.")
        time.sleep(0.5)


def main():
    if sys.argv[1:] not in (["status"], ["stop-old"], ["idle"]):
        raise SystemExit("Usage: stop_batches.py {status|stop-old|idle}")
    targets = scan()
    for pid, (_, script, locked) in sorted(targets.items()):
        print(f"{script.name} --jobs {TARGETS[script][0]} --cores 8 "
              f"PID={pid} {'batch' if locked else 'launcher'}", flush=True)
    if sys.argv[1] == "stop-old":
        stop(targets)
        return
    reason = locked_result()
    if not targets and not reason:
        print("No active target EpiATLAS batches or locks.")
    if reason and not targets:
        print(reason)
    if sys.argv[1] == "idle" and (targets or reason):
        raise SystemExit("EpiATLAS batch still active. Use stop-old first.")


if __name__ == "__main__":
    main()
