"""Replace this repository's running six-job epiatlas18 launcher with three jobs."""
import fcntl
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time


def identity(pid):
    try:
        fields = Path(f"/proc/{pid}/stat").read_text().rsplit(") ", 1)[1].split()
        return fields[19], fields[0]  # kernel start time and process state
    except (FileNotFoundError, ProcessLookupError):
        return None, None


def send(pid, start, sig):
    if start and identity(pid)[0] == start:
        try:
            os.kill(pid, sig)
        except ProcessLookupError:
            pass


def freeze_tree(pid, frozen, expected_start=None):
    start, state = identity(pid)
    if expected_start is not None and start != expected_start:
        raise SystemExit("Old launcher exited before the handover.")
    if not start or state == "Z" or pid in frozen:
        return
    if Path(f"/proc/{pid}").stat().st_uid != os.getuid():
        raise RuntimeError(f"Unexpected process owner for {pid}")
    frozen[pid] = start
    send(pid, start, signal.SIGSTOP)
    for _ in range(100):
        current, state = identity(pid)
        if current != start or state == "Z":
            return
        if state in ("T", "t"):
            break
        time.sleep(.05)
    else:
        raise RuntimeError(f"Could not pause PID {pid}; retry after its pending I/O.")
    children = set()
    for path in Path(f"/proc/{pid}/task").glob("*/children"):
        try:
            children.update(map(int, path.read_text().split()))
        except FileNotFoundError:
            pass
    for child in sorted(children):
        freeze_tree(child, frozen)


def check_locks(results):
    for path in [results / ".batch.lock", *results.glob("*/.fit.lock")]:
        if path.is_file():
            with path.open("rb") as f:
                try:
                    fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    raise SystemExit(f"A different worker still owns {path}; no new launch.")


def still_running(pid, birth):
    start, state = identity(pid)
    return start == birth and state not in ("Z", "X")


def main():
    if len(sys.argv) != 2 or not sys.argv[1].isdigit():
        raise SystemExit("Usage: python3 code/Real_data_analysis/epiatlas18/restart_3jobs.py OLD_LAUNCHER_PID")
    pid = int(sys.argv[1])
    proc = Path(f"/proc/{pid}")
    root = Path(__file__).resolve().parents[3]
    runner = root / "code/Real_data_analysis/epiatlas18/run.R"
    results = root / "results/epiatlas18_all23"
    rscript = shutil.which("Rscript")
    if not rscript or not runner.is_file() or not results.is_dir():
        raise SystemExit("Missing Rscript, run.R or the existing results directory.")
    start, _ = identity(pid)
    if not start or proc.stat().st_uid != os.getuid() or (proc / "cwd").resolve() != root:
        raise SystemExit("Old PID is absent or belongs to another user/repository; no signal sent.")
    args = os.fsdecode((proc / "cmdline").read_bytes()).rstrip("\0").split("\0")
    scripts = [(root / arg[7:]).resolve() for arg in args if arg.startswith("--file=")]
    expected = ["--args", "--jobs", "6", "--cores", "8"]
    if (proc / "exe").resolve().name != "R" or scripts != [runner] or args[-5:] != expected:
        raise SystemExit("Old PID does not match the six-job R launcher; no signal sent.")
    log_dir = root / "logs"
    log_dir.mkdir(exist_ok=True)
    log_path = log_dir / "epiatlas18_all23.log"
    with log_path.open("ab") as log:
        frozen = {}
        try:
            freeze_tree(pid, frozen, expected_start=start)
            for child, birth in reversed(list(frozen.items())):
                send(child, birth, signal.SIGTERM)
        finally:
            for child, birth in reversed(list(frozen.items())):
                send(child, birth, signal.SIGCONT)
        for _ in range(120):
            live = [p for p, b in frozen.items() if still_running(p, b)]
            if not live:
                break
            time.sleep(.5)
        else:
            raise SystemExit(f"Processes still exiting: {live}; no new launch.")
        check_locks(results)
        new = subprocess.Popen([rscript, str(runner), "--jobs", "3", "--cores", "8"],
            cwd=root, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
            start_new_session=True)
        print(f"Started jobs=3 cores=8, PID {new.pid}; log: {log_path}", flush=True)


if __name__ == "__main__":
    main()
