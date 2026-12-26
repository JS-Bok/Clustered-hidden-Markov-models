"""Four independent LCL HMMs at a time. Statistical work stays in the project R functions."""
import csv
import fcntl
import hashlib
import math
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
import time

import bic_handover
import download

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
DEST = ROOT / "results/zou_lcl75_bic"
LOGS = ROOT / "logs/zou_lcl75_bic"
LOCK = DEST / ".batch.lock"
STOP = DEST / ".stop"
SCRIPT = str(HERE / "bic_fit.R")
ORDERS = tuple(range(100, 1, -1))
JOBS, THREADS = 4, 22
FIELDS = ("M","chromosomes","bins","features","iterations","converged","relative_change",
          "loglik","df","BIC","distinct_rows","model_md5")
stopping = False


def log(*args):
    print(time.strftime("%F %T"), *args, flush=True)


def folder(m):
    return DEST / f"M{m}"


def result(m):
    path = folder(m) / "summary.tsv"
    if not path.is_file():
        return None
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != 1 or tuple(rows[0]) != FIELDS:
        raise ValueError(f"Malformed {path}")
    row = rows[0]
    n, g = int(row["bins"]), int(row["distinct_rows"])
    df = m*225 + g*(m-1)
    delta = -2*float(row["loglik"]) + df*math.log(n) - float(row["BIC"])
    valid = (int(row["M"]) == m and n == 14405156 and int(row["features"]) == 225
             and int(row["chromosomes"]) == THREADS and 1 <= g <= m and df == int(row["df"])
             and 2 <= int(row["iterations"]) <= 1000 and row["converged"] in ("TRUE","FALSE")
             and (row["converged"] == "TRUE" or int(row["iterations"]) == 1000)
             and abs(delta) < 0.001)
    model = folder(m) / f"HMM{m}.rds"
    if not valid or not model.is_file() or hashlib.md5(model.read_bytes()).hexdigest() != row["model_md5"]:
        raise ValueError(f"Inconsistent model or BIC in {path}. No overwrite.")
    return row


def collected():
    rows = {}
    for m in ORDERS:
        r = result(m)
        if r:
            rows[m] = r
    return rows


def write_table(name, fields, rows):
    path = DEST / name
    with tempfile.NamedTemporaryFile("w", dir=DEST, newline="", delete=False) as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(f.name, path)


def leading(rows):
    ok = [r for r in rows.values() if r["converged"] == "TRUE"]
    return min(ok, key=lambda r: (float(r["BIC"]),int(r["M"]))) if ok else None


def publish(rows):
    # Only converged fits enter the ranking. Publish the final choice only after all 99.
    best = leading(rows)
    report = []
    for m in sorted(rows):
        row = rows[m]
        diff = float(row["BIC"]) - float(best["BIC"]) if row["converged"] == "TRUE" else "NA"
        report.append(dict(row, delta_BIC=diff))
    write_table("bic.tsv", FIELDS + ("delta_BIC",), report)
    final = len(rows) == len(ORDERS) and all(r["converged"] == "TRUE" for r in rows.values())
    write_table("best.tsv", FIELDS, [best] if final else [])
    return final


def active():
    return [m for m in ORDERS if bic_handover.busy(folder(m) / ".fit.lock")]


def status():
    bic_handover.inspect_previous()
    rows = collected()
    running = active()
    bad = sorted(m for m, r in rows.items() if r["converged"] != "TRUE")
    best = leading(rows)
    print("BIC batch:", "active" if bic_handover.busy(LOCK) else "idle",
          f"finished={len(rows)}/{len(ORDERS)} converged={len(rows)-len(bad)}",
          f"running={running} nonconverged={bad}")
    for m in running:
        f = folder(m) / "hmm_iterations.tsv"
        it = f.read_text().strip().splitlines()[-1].split("\t")[1] if f.is_file() else "starting"
        print(f"  M={m} EM={it} log={LOGS}/M{m}.log")
    if best:
        label = "Selected" if len(rows)==len(ORDERS) and not bad else "Provisional"
        print(f"{label} M={best['M']} BIC={best['BIC']}")
    failed = DEST / "failures.tsv"
    if failed.exists():
        for line in failed.read_text().splitlines()[1:]:
            print("Failed last attempt:", line)


def preflight(mode, cache):
    for cmd in ("Rscript","flock"):
        if not shutil.which(cmd):
            raise RuntimeError(f"Missing {cmd}")
    allowed = len(os.sched_getaffinity(0))
    log(f"{JOBS} jobs x {THREADS} threads, {allowed} logical CPUs visible to this process")
    if allowed < JOBS*THREADS:
        log("WARNING: fewer than 88 logical CPUs available. The jobs will share CPUs.")
    download.validate_manifest()
    env = dict(os.environ, LCL_BIC_CACHE=cache)
    env.pop("LCL_BIC_COLUMNS_OK", None)
    if not (download.DATA/"ready.rds").exists() and not (DEST/"ready.rds").exists():
        for r in download.TRACKS:
            p = download.DATA / "columns" / (r["feature"] + ".bits")
            if not p.is_file() or download.sha(p) != r["column_sha256"]:
                raise RuntimeError(f"Missing or unverified {p}. Check the previous data/zou_lcl75 input.")
        env["LCL_BIC_COLUMNS_OK"] = "1"
    subprocess.run(["Rscript", SCRIPT, mode], check=True, env=env, stdin=subprocess.DEVNULL)


def launch(m, slot, cache):
    folder(m).mkdir(exist_ok=True)
    path = LOGS / f"M{m}.log"
    cmd = ["flock","-n","-E","73","-F",str(folder(m)/".fit.lock"),
           "Rscript",SCRIPT,"fit",str(m)]
    with path.open("ab") as f:
        proc = subprocess.Popen(cmd, stdin=subprocess.DEVNULL, stdout=f, stderr=subprocess.STDOUT,
                                env=dict(os.environ, LCL_BIC_CACHE=cache))
    log(f"slot={slot+1} M={m} PID={proc.pid} log={path}")
    return proc


def request_stop(*_):
    global stopping
    stopping = True


def schedule(rows, caches):
    # Long jobs first. Refill individual slots immediately, with no barrier between waves.
    pending = [m for m in ORDERS if m not in rows]
    live, failures = {}, []
    write_table("failures.tsv", ("M","exit","details"), failures)
    try:
        while live or pending:
            if STOP.is_file():
                request_stop()
            if stopping:
                break
            for slot in range(JOBS):
                if stopping:
                    break
                if slot in live:
                    m, proc = live[slot]
                    rc = proc.poll()
                    if rc is None:
                        continue
                    del live[slot]
                    try:
                        row = result(m)
                        if rc or not row:
                            raise RuntimeError(f"See {LOGS}/M{m}.log")
                    except (OSError,ValueError,RuntimeError) as exc:
                        failures.append(dict(M=m,exit=rc,details=str(exc)))
                        write_table("failures.tsv", ("M","exit","details"), failures)
                        log(f"M={m} failed: {exc}")
                    else:
                        rows[m] = row
                        publish(rows)
                        log(f"{len(rows)}/{len(ORDERS)} M={m} BIC={row['BIC']} converged={row['converged']}")
                if pending and not stopping:
                    m = pending.pop(0)
                    live[slot] = (m, launch(m, slot, caches[slot]))
            if live:
                time.sleep(2)
    finally:
        # Only our still-attached child processes. Never send a signal to a saved PID.
        for _, child in live.values():
            if child.poll() is None:
                child.terminate()
        for _, child in live.values():
            child.wait()
    if stopping:
        log("Stopped. Resume with bic.sh start.")
        return 130
    rows = collected()
    final = publish(rows)
    if leading(rows):
        subprocess.run(["Rscript",SCRIPT,"plot"], stdin=subprocess.DEVNULL, check=True)
    if not final or failures:
        log(f"INCOMPLETE: {len(rows)}/{len(ORDERS)} fits, failures={len(failures)}. Check bic.tsv and failures.tsv.")
        return 1
    best = leading(rows)
    log(f"DONE {len(rows)}/{len(ORDERS)}. Minimum BIC at M={best['M']} BIC={best['BIC']}")
    if int(best["M"]) in (min(ORDERS),max(ORDERS)):
        log("Minimum is at the search boundary. Interpret within the tested range.")
    return 0


def main(action):
    if not sys.platform.startswith("linux") or not Path("/proc/self/stat").is_file():
        raise SystemExit("Run on the Linux analysis server with /proc.")
    os.chdir(ROOT)
    if action == "status":
        status()
        return 0
    if action == "stop":
        if bic_handover.busy(LOCK):
            STOP.touch()
            log("BIC stop requested. Current uncheckpointed EM steps may be lost.")
        else:
            log("No BIC controller is active.")
        return 0
    if action not in ("start","switch","check"):
        raise SystemExit("Use bic.sh")
    DEST.mkdir(parents=True,exist_ok=True)
    LOGS.mkdir(parents=True,exist_ok=True)
    with LOCK.open("a+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            log("BIC batch is already active. No action.")
            return 0
        if active():
            raise RuntimeError("A BIC worker is still active. No new launch.")
        STOP.unlink(missing_ok=True)
        signal.signal(signal.SIGTERM, request_stop)
        signal.signal(signal.SIGINT, request_stop)
        with tempfile.TemporaryDirectory(prefix="lcl_bic_") as tmp:
            caches = [str(Path(tmp) / str(i)) for i in range(JOBS)]
            for path in caches:
                Path(path).mkdir()
            log("Checking inputs and R engine before handover.")
            preflight("check" if action=="check" else "prepare", caches[0])
            rows = collected()
            if action=="check":
                status()
                log("Checks passed. No previous jobs stopped.")
                return 0
            publish(rows)
            if stopping or STOP.is_file():
                return 130
            if len(rows) < len(ORDERS):
                bic_handover.handover(stop_old=(action=="switch"))
            else:
                log("All orders already fitted. No previous jobs stopped.")
            return schedule(rows, caches)


if __name__ == "__main__":
    try:
        sys.exit(main(sys.argv[1]))
    except Exception as exc:
        log("ERROR", exc)
        raise
