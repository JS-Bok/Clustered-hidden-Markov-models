"""Linux only. Identify the two requested EpiATLAS launchers in this checkout."""
import fcntl
import os
from pathlib import Path
import re
import signal
import sys
import time

ROOT = Path(__file__).resolve().parents[3]
PROC = Path("/proc")
BATCH = ROOT / "code/Real_data_analysis/epiatlas18"
TARGETS = {
    BATCH / "run.R": ("3", ROOT / "results/epiatlas18_all23"),
    BATCH / "run_patterns_queue.R": ("6", ROOT / "results/epiatlas_patterns_all23"),
}

# Use the same guarded process-tree and flock checks as the previous handover.
# Only its helpers are imported. Its main() would start a new batch.
sys.path.insert(0, str(BATCH))
from restart_3jobs import freeze_tree, identity, send, still_running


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
    proc = PROC / str(pid)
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
    except (OSError, ValueError, IndexError):
        pass
    return None


def scan():
    found = {}
    for entry in PROC.iterdir():
        if entry.name.isdigit():
            pid = int(entry.name)
            match = match_process(pid)
            if match:
                found[pid] = match
    return found


def locked_result():
    # A pathname may persist indefinitely. Only a failed nonblocking flock is busy.
    busy = {}
    for _, out in TARGETS.values():
        for path in [out / ".batch.lock", *sorted(out.glob("*/.fit.lock"))]:
            try:
                with path.open("rb") as stream:
                    try:
                        fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
                    except BlockingIOError:
                        stat = os.fstat(stream.fileno())
                        busy[path] = (stat.st_dev, stat.st_ino)
            except FileNotFoundError:
                continue
    return busy


def role(argv):
    if "--vanilla" in argv and "-e" in argv and "MASTER=localhost" in argv:
        expr = argv[argv.index("-e") + 1:][:1]
        worker = "tryCatch(parallel:::.workRSOCK,error=function(e)parallel:::.slaveRSOCK)()"
        if expr == [worker] and any(re.fullmatch(r"PORT=\d+", s) for s in argv):
            return "PSOCK"
    if len(argv) == 5 and argv[1:4] == ["--vanilla", "-s", "-f"] and re.fullmatch(
            r"renv-watchdog-[a-zA-Z0-9]+\.R", Path(argv[4]).name):
        return "renv-watchdog"
    return next((Path(s[7:]).name for s in argv if s.startswith("--file=")), "other")


def inspect_fd(proc, fd, expected):
    """Report open descriptors, distinguishing an inherited lock from a mere open."""
    pid = int(proc.name)
    stamp, state = identity(pid)
    if not stamp or state in ("X", "Z") or proc.stat().st_uid != os.getuid():
        return None
    argv = os.fsdecode((proc / "cmdline").read_bytes()).rstrip("\0").split("\0")
    program = (proc / "exe").resolve(strict=True).name
    ppid = int((proc / "stat").read_text().rsplit(") ", 1)[1].split()[1])
    info = (proc / "fdinfo" / fd.name).read_text()
    # The FLOCK writer is the original process. Do not act on an active writer
    # or on a descriptor if the kernel cannot establish the lock type.
    writer = re.search(r"^lock:\s+\d+:\s+FLOCK\s+ADVISORY\s+WRITE\s+(\d+)\s", info, re.M)
    inherited = False
    if writer and int(writer[1]) > 1:
        try:
            (PROC / writer[1]).stat()
        except FileNotFoundError:
            inherited = True
    kind = role(argv)
    eligible = (program == "R" and ppid == 1 and kind in ("PSOCK", "renv-watchdog")
                and inherited and (proc / "cwd").resolve(strict=True) == ROOT)
    stat = fd.stat()
    if (stat.st_dev, stat.st_ino) != expected or identity(pid)[0] != stamp:
        return None
    return pid, stamp, ppid, state, program, kind, eligible


def report_locks(busy):
    by_inode = {inode: path for path, inode in busy.items()}
    found = {path: {} for path in busy}
    for proc in PROC.iterdir():
        if not proc.name.isdigit() or int(proc.name) == os.getpid():
            continue
        try:
            if proc.stat().st_uid != os.getuid():
                continue
            for fd in (proc / "fd").iterdir():
                try:
                    st = fd.stat()
                    inode = (st.st_dev, st.st_ino)
                    if inode not in by_inode:
                        continue
                    entry = inspect_fd(proc, fd, inode)
                    if entry:
                        found[by_inode[inode]][fd] = entry
                except (OSError, ValueError, IndexError):
                    continue
        except OSError:
            continue
    for path, descriptors in found.items():
        print(f"Busy: {path.relative_to(ROOT)}", flush=True)
        if not descriptors:
            print("  No visible local descriptor. Check again; no signal sent.")
        for pid, _, ppid, state, program, kind, eligible in descriptors.values():
            flag = "orphan candidate" if eligible else "diagnostic only"
            print(f"  PID={pid} PPID={ppid} state={state} {program} {kind} ({flag})", flush=True)
    return found


def recover_helpers():
    """Explicit recovery only. Require proof for every busy sample before signalling."""
    if scan():
        raise SystemExit("A target launcher is running. Use switch, not recover.")
    busy = locked_result()
    if not busy:
        return
    found = report_locks(busy)
    pending = {}
    for path, entries in found.items():
        if (path.name != ".fit.lock" or not re.fullmatch(r"IHECRE\d+\.\d+", path.parent.name)
                or path.resolve() != path or path.stat().st_nlink != 1 or not entries):
            raise SystemExit("Unverified lock or active batch. No signals sent. Retry status.")
        for fd, entry in entries.items():
            if not entry[-1]:
                raise SystemExit("An unverified process remains. No signals sent. Retry status.")
            pending[fd] = (busy[path], entry)
    if not hasattr(os, "pidfd_open") or not hasattr(signal, "pidfd_send_signal"):
        raise SystemExit("This system lacks pidfd support. No signals sent. Retry start after exit.")
    handles = {}
    try:
        for fd, (inode, entry) in pending.items():
            pid = entry[0]
            if pid not in handles:
                handles[pid] = os.pidfd_open(pid)
            current = inspect_fd(fd.parent.parent, fd, inode)
            # R can move between running and sleeping during inspection.
            if not current or current[:3] + current[4:] != entry[:3] + entry[4:]:
                raise SystemExit("A process changed during inspection. Retry status.")
        if scan() or locked_result() != busy:
            raise SystemExit("Batch or lock state changed. Retry status.")
        for pid, handle in handles.items():
            print(f"Sending SIGTERM to verified detached helper PID={pid}.", flush=True)
            try:
                signal.pidfd_send_signal(handle, signal.SIGTERM)
            except ProcessLookupError:
                pass
    except (OSError, ValueError, IndexError) as exc:
        raise SystemExit(f"Cannot verify or signal detached helper: {exc}. Retry status.")
    finally:
        for handle in handles.values():
            os.close(handle)
    wait_until_idle({})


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
    wait_until_idle(frozen)


def wait_until_idle(frozen):
    until = time.monotonic() + 120
    while True:
        live = [pid for pid, stamp in frozen.items() if still_running(pid, stamp)]
        busy = locked_result()
        if not live and not busy:
            if scan():
                raise SystemExit("A target batch appeared during shutdown. Check status.")
            print("Both EpiATLAS queues are idle. Batch and sample locks are free.")
            return
        if time.monotonic() >= until:
            if live:
                print(f"Still exiting: {live}.")
            else:
                print("Tracked launchers and descendants exited. Remaining open files:")
            if busy:
                report_locks(busy)
            raise SystemExit("No new panels started. Retry start 23 after release or inspect status.")
        time.sleep(0.5)


def main():
    if sys.argv[1:] not in (["status"], ["stop-old"], ["idle"], ["recover"]):
        raise SystemExit("Usage: stop_batches.py {status|stop-old|idle|recover}")
    targets = scan()
    for pid, (_, script, locked) in sorted(targets.items()):
        print(f"{script.name} --jobs {TARGETS[script][0]} --cores 8 "
              f"PID={pid} {'batch' if locked else 'launcher'}", flush=True)
    if sys.argv[1] == "stop-old":
        stop(targets)
        return
    if sys.argv[1] == "recover":
        recover_helpers()
        return
    if targets:
        if sys.argv[1] == "idle":
            raise SystemExit("EpiATLAS batch still active. Use stop-old first.")
        return
    busy = locked_result()
    if not busy:
        print("No active target EpiATLAS batches or locks.")
        return
    report_locks(busy)
    if sys.argv[1] == "idle":
        raise SystemExit("Locks still busy. Retry start 23 after release or inspect status.")


if __name__ == "__main__":
    main()
