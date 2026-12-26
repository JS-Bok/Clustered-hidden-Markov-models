"""Linux handover for the known LCL, CLL and EpiATLAS jobs in this project."""
import fcntl
import os
from pathlib import Path
import re
import signal
import sys
import time

ROOT = Path(__file__).resolve().parents[3]
ANALYSIS = Path("code/Real_data_analysis")
LEGACY = ROOT.parent / "Clustered-hidden-Markov-models_CLL_FB_a95c295"
ROOTS = (ROOT, LEGACY) if LEGACY.is_dir() and not LEGACY.is_symlink() else (ROOT,)
PANELS = {"panels.R": ("PT37", "PTR60", "PTE96"), "pae69.R": ("PAE69",),
          "ae69_pa30.R": ("AE69", "PA30")}
EPIDIRS = ("epiatlas18_all23", "epiatlas_patterns_all23")
QUEUE_LOCK = Path("results/.cll13_AE69_PA30.lock")
QUEUE_LABEL = "AE69 -> PA30 queue"
PROC = Path("/proc")
sys.path.insert(0, str(ROOT / ANALYSIS / "epiatlas18"))
from restart_3jobs import freeze_tree, identity, send, still_running


def busy(path):
    try:
        with path.open("rb") as f:
            try:
                fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                st = os.fstat(f.fileno())
                return st.st_dev, st.st_ino
    except FileNotFoundError:
        pass
    return None


def previous_locks():
    paths = []
    for root in ROOTS:
        out = root / "results"
        paths.extend([out / "epiatlas_cll13/.fit.lock", root / QUEUE_LOCK])
        for tags in PANELS.values():
            paths.extend(out / ("epiatlas_cll13_" + t) / ".fit.lock" for t in tags)
    out = ROOT / "results"
    for name in EPIDIRS:
        paths.append(out / name / ".batch.lock")
        paths.extend((out / name).glob("*/.fit.lock"))
    paths.append(out / "zou_lcl75/.switch.lock")
    paths.extend(out / "zou_lcl75" / m / ".fit.lock" for m in ("M85","M100"))
    locks = {}
    for path in paths:
        key = busy(path)
        if key is not None:
            locks[key] = path
    return locks


def classify(cwd, exe, argv):
    """Match the installed launchers, not a substring of a shell command."""
    if cwd not in ROOTS:
        return None
    cll = cwd / ANALYSIS / "epiatlas_cll"
    if exe == "bash" and len(argv) == 4 and argv[2] == "_run":
        if ((cwd / argv[1]).resolve() == cll / "ae69_pa30.sh" and
                re.fullmatch(r"[1-9]|1[0-9]|2[0-3]", argv[3])):
            return QUEUE_LABEL
    if exe != "R":
        return None
    files = [(cwd / a[7:]).resolve() for a in argv if a.startswith("--file=")]
    if len(files) != 1 or "-e" in argv:
        return None
    script = files[0]
    args = argv[argv.index("--args")+1:] if "--args" in argv else []
    if script.parent == cll and len(args) >= 2 and args[0] == "fit":
        if not re.fullmatch(r"[1-9]|1[0-9]|2[0-3]", args[-1]):
            return None
        if script.name == "fit.R" and len(args) == 2:
            return "CLL PAT61"
        if len(args) == 3 and args[1] in PANELS.get(script.name, ()):
            return "CLL " + args[1]
    # The separate checkout was used only for CLL.
    if cwd != ROOT:
        return None
    if script == ROOT / ANALYSIS / "zou_lcl75/main.R" and args in (["fit","85"],["fit","100"]):
        return "previous Zou M" + args[1]
    if script.parent != ROOT / ANALYSIS / "epiatlas18":
        return None
    if script.name in ("run.R","run_patterns.R","run_patterns_queue.R"):
        opts = args[1:] if args[:1] == ["--batch-locked"] else args
        if re.fullmatch(r"(?:(?:--jobs|--cores)(?:=| )[1-9]\d* ?)*", " ".join(opts)):
            return "EpiATLAS " + script.name
    # Also recognize a detached single-sample worker, only in the original result tree.
    if script.name == "run_patterns_queue.R" and args[:1] == ["--screen"]:
        args = args[1:]
    elif script.name not in ("fit_sample.R","run_patterns.R") or len(args) != 4:
        return None
    if len(args) in (3,4):
        out = (ROOT / args[1]).resolve()
        if out.parent in [ROOT / "results" / k for k in EPIDIRS] and re.fullmatch(r"IHECRE\d+\.\d+",out.name):
            return "EpiATLAS " + out.name
    return None


def command(proc):
    return os.fsdecode((proc / "cmdline").read_bytes()).rstrip("\0").split("\0")


def identify(pid):
    proc = PROC / str(pid)
    try:
        if proc.stat().st_uid != os.getuid():
            return None
        start, state = identity(pid)
        if not start or state in ("X","Z"):
            return None
        cwd = (proc / "cwd").resolve(strict=True)
        if cwd not in ROOTS:
            return None
        exe = (proc / "exe").resolve(strict=True).name
        argv = command(proc)
        label = classify(cwd, exe, argv)
        if label and still_running(pid,start):
            return start, cwd, label
    except (OSError, ValueError, IndexError):
        pass
    return None


def scan():
    found = {}
    for proc in PROC.iterdir():
        if proc.name.isdecimal():
            pid = int(proc.name)
            item = identify(pid)
            if item:
                found[pid] = item
    return found


def open_files(pid):
    for fd in (PROC / str(pid) / "fd").iterdir():
        try:
            st = fd.stat()
            yield st.st_dev, st.st_ino
        except (FileNotFoundError, ProcessLookupError):
            pass


def parent_pid(proc):
    # In /proc/PID/stat the two fields after "(comm)" are state and PPID.
    return int((proc / "stat").read_bytes().rsplit(b") ", 1)[1].split()[1])


def queue_lock_owner(path, key, starts):
    # ae69_pa30.sh uses "flock -o LOCK bash ... _run N". The outer flock
    # alone holds LOCK and exits when bash exits. Never signal that parent.
    root = path.parent.parent
    if root not in ROOTS or path != root / QUEUE_LOCK:
        return None
    for pid, start in starts.items():
        if identify(pid) != (start, root, QUEUE_LABEL):
            continue
        proc = PROC / str(pid)
        try:
            ppid = parent_pid(proc)
            parent = PROC / str(ppid)
            birth, _ = identity(ppid)
            if (ppid <= 1 or not birth or parent.stat().st_uid != os.getuid() or
                    (parent / "exe").resolve(strict=True).name != "flock" or
                    (parent / "cwd").resolve(strict=True) != root):
                continue
            argv = command(parent)
            if (len(argv) != 10 or argv[1:5] != ["-n", "-E", "73", "-o"] or
                    (root / argv[5]).resolve() != path or
                    argv[6:] != command(proc)):
                continue
            if (key in open_files(ppid) and still_running(ppid, birth) and
                    parent_pid(proc) == ppid and still_running(pid, start)):
                return ppid
        except (OSError, ValueError, IndexError):
            continue
    return None


def inspect_previous():
    jobs = scan()
    for pid, (_, cwd, name) in jobs.items():
        print(f"Previous: {name} PID={pid} in {cwd}", flush=True)
    locks = previous_locks()
    print(f"Previous analysis drivers: {len(jobs)}, active locks: {len(locks)}", flush=True)
    for key, path in locks.items():
        print(f"  locked: {path}", flush=True)
        if path.name == QUEUE_LOCK.name:
            owner = queue_lock_owner(path, key, {pid: item[0] for pid, item in jobs.items()})
            print(f"  Queue lock verified: parent flock PID={owner}" if owner else
                  "  Queue lock unverified. Switch requires a verified owner.", flush=True)
    return jobs, locks


def verify_locks(frozen, locks):
    # Recheck after pausing the drivers. Only the known AE69/PA30 queue
    # lock can belong to an external parent. All fit locks stay in-tree.
    missing = dict(locks)
    for key, path in locks.items():
        if path.name == QUEUE_LOCK.name:
            if queue_lock_owner(path, key, frozen) is None:
                raise RuntimeError(f"Unverified AE69/PA30 queue lock. No TERM sent: {path}")
            del missing[key]
    for pid, birth in frozen.items():
        if not missing or not still_running(pid,birth):
            continue
        for key in open_files(pid):
            missing.pop(key, None)
    if missing:
        raise RuntimeError("Unidentified active lock. No TERM sent: " +
                           ", ".join(str(p) for p in missing.values()))


def handover(stop_old):
    jobs, locks = inspect_previous()
    if not jobs and not locks:
        return
    if not stop_old:
        raise RuntimeError("Previous analyses are running. Use bic.sh switch for a handover.")
    # Do not race an old data preparation. No signal to its downloader or to other users.
    if any(p.name == ".switch.lock" for p in locks.values()):
        raise RuntimeError("Earlier Zou preparation is still running. Wait for its log and retry.")
    frozen = {}
    try:
        # Stop the sequential AE69/PA30 queue before touching its R child.
        for pid, item in sorted(jobs.items(), key=lambda p: "queue" not in p[1][2]):
            if pid in frozen or identify(pid) != item:
                continue
            freeze_tree(pid, frozen, expected_start=item[0])
            if identify(pid) != item:
                raise RuntimeError("Previous job identity changed. Retry switch.")
        if any(p not in frozen or jobs.get(p) != item for p,item in scan().items()):
            raise RuntimeError("The job list changed during handover. Retry switch.")
        verify_locks(frozen, previous_locks())
        for pid, start in reversed(list(frozen.items())):
            print(f"TERM verified previous job or descendant PID={pid}", flush=True)
            send(pid, start, signal.SIGTERM)
    finally:
        for pid, start in reversed(list(frozen.items())):
            send(pid, start, signal.SIGCONT)
    deadline = time.monotonic() + 120
    while time.monotonic() < deadline:
        if not any(still_running(p,b) for p,b in frozen.items()) and not previous_locks() and not scan():
            print("Previous analyses stopped. Saved results retained.", flush=True)
            return
        time.sleep(1)
    raise RuntimeError("Earlier jobs or locks still present. No forced kill or new fits.")
