"""Target only the current user's existing PTE96 panel, on Linux."""
import fcntl
import os
from pathlib import Path
import re
import signal
import sys
import time

ROOT = Path(__file__).resolve().parents[3]
OLD = ROOT.parent / "Clustered-hidden-Markov-models_CLL_FB_a95c295"
ROOTS = sorted({p.resolve() for p in (ROOT, OLD) if p.is_dir()})
PANEL = Path("code/Real_data_analysis/epiatlas_cll/panels.R")
LOCK = Path("results/epiatlas_cll13_PTE96/.fit.lock")
sys.path.insert(0, str(ROOT / "code/Real_data_analysis/epiatlas18"))
from restart_3jobs import identity, freeze_tree, send, still_running


def is_pte(cwd, exe, args):
    if cwd not in ROOTS or exe != "R" or len(args) < 6:
        return False
    if args[-4:-1] != ["--args", "fit", "PTE96"] or not re.fullmatch(r"[1-9]|1\d|2[0-3]", args[-1]):
        return False
    files = [(cwd / a[7:]).resolve() for a in args[:-4] if a.startswith("--file=")]
    return files == [(cwd / PANEL).resolve()] and (cwd / PANEL).is_file()


def identify(pid):
    proc = Path("/proc") / str(pid)
    try:
        if proc.stat().st_uid != os.getuid():
            return None
        start, state = identity(pid)
        if not start or state in ("Z", "X"):
            return None
        args = os.fsdecode((proc / "cmdline").read_bytes()).rstrip("\0").split("\0")
        if args[-4:-1] != ["--args", "fit", "PTE96"]:
            return None
        cwd = (proc / "cwd").resolve(strict=True)
        exe = (proc / "exe").resolve(strict=True).name
        if is_pte(cwd, exe, args) and still_running(pid, start):
            return (pid, start, cwd)
    except (ProcessLookupError, FileNotFoundError, PermissionError):
        return None
    return None


def running():
    found = []
    for proc in Path("/proc").iterdir():
        if proc.name.isdecimal():
            item = identify(int(proc.name))
            if item:
                found.append(item)
    return found


def busy_locks():
    busy = set()
    for root in ROOTS:
        path = root / LOCK
        if path.exists():
            with path.open("rb") as f:
                try:
                    fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    st = os.fstat(f.fileno())
                    busy.add((st.st_dev, st.st_ino))
    return busy


def matches_lock(pid, busy):
    # A different unidentified process holding a PTE96 lock is a reason to
    # abort, even if a matching command line was also found in the other tree.
    if not busy:
        return True
    for item in (Path("/proc") / str(pid) / "fd").iterdir():
        try:
            st = item.stat()
        except (FileNotFoundError, ProcessLookupError):
            continue
        if busy == {(st.st_dev, st.st_ino)}:
            return True
    return False


def stop_panel(target):
    pid, start, cwd = target
    if identify(pid) != target or not matches_lock(pid, busy_locks()):
        raise SystemExit("PTE96 process or lock changed. Check status before retrying.")
    print(f"Stopping only PTE96: PID {pid}, cwd {cwd}. Saved files stay in place.", flush=True)
    frozen = {}
    try:
        freeze_tree(pid, frozen, expected_start=start)
        if identify(pid) != target:
            raise SystemExit("PTE96 identity changed during handover.")
        for child, birth in reversed(list(frozen.items())):
            send(child, birth, signal.SIGTERM)
    finally:
        for child, birth in reversed(list(frozen.items())):
            send(child, birth, signal.SIGCONT)
    for _ in range(240):
        if not any(still_running(p, b) for p, b in frozen.items()) and not busy_locks():
            return
        time.sleep(.5)
    raise SystemExit("PTE96 is still exiting or its lock is busy. No forced kill or launch.")


def main(mode):
    if mode not in ("status", "check", "stop", "idle"):
        raise SystemExit("Use run.sh")
    if not sys.platform.startswith("linux") or not Path("/proc/self/cmdline").is_file():
        raise SystemExit("PTE96 handover requires Linux with /proc.")
    targets = running()
    busy = busy_locks()
    print("PTE96:", ", ".join(f"PID {p} ({wd})" for p, _, wd in targets) or "no matching driver",
          f"({len(busy)} busy lock(s))", flush=True)
    if mode == "status":
        return
    if len(targets)>1 or (busy and (not targets or not matches_lock(targets[0][0], busy))):
        raise SystemExit("Ambiguous PTE96 process or lock. No signal sent, no new launch.")
    if mode == "check":
        return
    if mode == "stop" and targets:
        stop_panel(targets[0])
    if busy_locks() or running():
        raise SystemExit("PTE96 still active. Use switch for the requested handover.")
    print("PTE96 is idle.", flush=True)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv)==2 else "")
