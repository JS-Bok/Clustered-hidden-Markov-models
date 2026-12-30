"""Four independent LCL fits at a time. Statistical work stays in the project R functions."""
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
RUNS = {
    "hmm": ("zou_lcl75_bic", "bic_fit.R"),
    "chmm": ("zou_lcl75_chmm_bic", "bic_chmm.R"),
    "chmm-refit": ("zou_lcl75_chmm_bic_n10_e6", "bic_refit.R"),
    "two-marks": ("zou_lcl75_ac_me1", "bic_two_marks.R"),
}
MODE = sys.argv[1] if len(sys.argv) > 1 and sys.argv[1] in RUNS else "hmm"
CHMM = MODE != "hmm"
TWO_MARKS = MODE == "two-marks"
TRACE = MODE in ("chmm-refit", "two-marks")
FEATURES = 150 if TWO_MARKS else 225
RUN, R_FILE = RUNS[MODE]
HMM_DEST = ROOT / "results" / RUNS["hmm"][0]
DEST = ROOT / "results" / RUN
LOGS = ROOT / "logs" / RUN
LOCK = DEST / ".batch.lock"
STOP = DEST / ".stop"
SCRIPT = str(HERE / R_FILE)
ALL_ORDERS = tuple(range(100, 1, -1))
ORDERS = (100, 80, 60, 40) if TWO_MARKS else ALL_ORDERS
JOBS, THREADS = 4, 22
HMM_FIELDS = ("M","chromosomes","bins","features","iterations","converged","relative_change",
          "loglik","df","BIC","distinct_rows","model_md5")
SUMMARY = ("states","groups","status","lambda","chromosomes","bins","features",
           "hmm_loglik","chmm_loglik","hmm_BIC","chmm_BIC")
CHMM_FIELDS = ("M","groups","M_minus_G","status","lambda","chmm_BIC","hmm_BIC","delta_vs_hmm",
               "chmm_loglik","hmm_loglik","df","chromosomes","bins","features")
FIELDS = CHMM_FIELDS if CHMM else HMM_FIELDS
REFIT_FIELDS = ("EM", "em_converged", "admm_at_cap", "admm_unconverged")
if TRACE:
    FIELDS += REFIT_FIELDS
SCORE = "chmm_BIC" if CHMM else "BIC"
stopping = False


def log(*args):
    print(time.strftime("%F %T"), *args, flush=True)


def folder(m):
    return DEST / f"M{m}"


def hmm_result(m, base):
    path = base / "summary.tsv"
    if not path.is_file():
        return None
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != 1 or tuple(rows[0]) != HMM_FIELDS:
        raise ValueError(f"Malformed {path}")
    row = rows[0]
    n, g = int(row["bins"]), int(row["distinct_rows"])
    df = m*FEATURES + g*(m-1)
    delta = -2*float(row["loglik"]) + df*math.log(n) - float(row["BIC"])
    valid = (int(row["M"]) == m and n == 14405156 and int(row["features"]) == FEATURES
             and int(row["chromosomes"]) == THREADS and 1 <= g <= m and df == int(row["df"])
             and 2 <= int(row["iterations"]) <= 1000 and row["converged"] in ("TRUE","FALSE")
             and (row["converged"] == "TRUE" or int(row["iterations"]) == 1000)
             and abs(delta) < 0.001)
    model = base / f"HMM{m}.rds"
    if not valid or not model.is_file() or hashlib.md5(model.read_bytes()).hexdigest() != row["model_md5"]:
        raise ValueError(f"Inconsistent model or BIC in {path}. No overwrite.")
    return row


def refit_stats(base, lam, row):
    # Convergence is diagnostic only. Keep the same BIC ranking and lambda=0 rule.
    path = base / "lambda.tsv"
    with path.open(newline="", encoding="utf-8") as f:
        steps = list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
    selected = [r for r in steps if r["selected"] == "TRUE"]
    if not steps or len(selected) != int(lam > 0):
        raise ValueError(f"Invalid lambda trace in {path}")
    if not selected:
        return dict.fromkeys(REFIT_FIELDS, "")
    s = selected[0]
    if not (float(s["lambda"]) == lam and abs(float(s["BIC"]) - float(row["chmm_BIC"])) < .001
            and 2 <= int(s["EM"]) <= 30 and s["em_converged"] in ("TRUE", "FALSE")
            and 0 <= int(s["admm_unconverged"]) <= int(s["admm_at_cap"]) <= int(s["EM"])):
        raise ValueError(f"Selected lambda inconsistent with {path}")
    return {k: s[k] for k in REFIT_FIELDS}


def chmm_result(m):
    base = folder(m)
    marker = base / "complete.md5"
    if not marker.is_file():
        return None
    path = base / "summary.tsv"
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != 1 or tuple(rows[0]) != SUMMARY or None in rows[0].values():
        raise ValueError(f"Malformed {path}")
    row = rows[0]
    hmm = hmm_result(m, (DEST / "hmm" if TWO_MARKS else HMM_DEST) / f"M{m}")
    if (not hmm or hmm["converged"] != "TRUE" or int(row["states"]) != m
            or any(row[k] != hmm[k] for k in ("bins","features","chromosomes"))
            or abs(float(row["hmm_BIC"]) - float(hmm["BIC"])) >= 0.001
            or abs(float(row["hmm_loglik"]) - float(hmm["loglik"])) >= 0.001):
        raise ValueError(f"Mismatch with source HMM in {path}")
    files = [path]
    lam = float(row["lambda"])
    row["M"] = row.pop("states")
    if lam == 0:
        if row["status"] != "hmm_fallback" or any(row[k] for k in ("chmm_BIC","chmm_loglik","groups")):
            raise ValueError(f"Unexpected CHMM values in {path}")
        row.update(M_minus_G="", df="", delta_vs_hmm="")
    else:
        g = int(row["groups"])
        df = m*FEATURES + g*(m-1)
        bic = float(row["chmm_BIC"])
        expected = -2*float(row["chmm_loglik"]) + df*math.log(int(row["bins"]))
        if not (0 < lam < 1 and 1 <= g <= m and abs(expected-bic) < 0.001
                and row["status"] == ("clustered" if g < m else "no_fusion")):
            raise ValueError(f"Inconsistent CHMM or BIC in {path}")
        row.update(M_minus_G=m-g, df=df, delta_vs_hmm=bic-float(row["hmm_BIC"]))
        files.extend([base / f"CHMM{m}.rds", base / "groups.tsv", base / "row_distances.tsv"])
    hashes = [f"{hashlib.md5(p.read_bytes()).hexdigest()} {p.name}" for p in files]
    if hashes != marker.read_text().splitlines():
        raise ValueError(f"Changed CHMM results in {base}. No overwrite.")
    if TRACE:
        row.update(refit_stats(base, lam, row))
    return row


def result(m):
    return chmm_result(m) if CHMM else hmm_result(m, folder(m))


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


def eligible(row):
    return row["status"] != "hmm_fallback" if CHMM else row["converged"] == "TRUE"


def leading(rows):
    ok = (r for r in rows.values() if eligible(r))
    return min(ok, key=lambda r: (float(r[SCORE]),int(r["M"])), default=None)


def publish(rows):
    # A lambda=0 return completes an order but contributes no CHMM score.
    best = leading(rows)
    report = []
    for m in sorted(rows):
        row = rows[m]
        diff = float(row[SCORE]) - float(best[SCORE]) if eligible(row) else ("" if CHMM else "NA")
        report.append(dict(row, delta_BIC=diff))
    write_table("bic.tsv", FIELDS + ("delta_BIC",), report)
    final = len(rows) == len(ORDERS) and (CHMM or all(eligible(r) for r in rows.values()))
    write_table("best.tsv", FIELDS, [best] if final and best else [])
    return final


def active():
    return [m for m in ORDERS if bic_handover.busy(folder(m) / ".fit.lock")]


def status():
    if MODE == "chmm-refit":
        print(f"{RUN}: Newton > 1e-10, EM tolerance 1e-6")
    if TWO_MARKS:
        print(f"{RUN}: H3K27ac + H3K4me1, 75 donors, HMM -> CHMM, {JOBS} x {THREADS} threads")
        print("chmm-refit:", "active" if batch_busy(ROOT / "results" / RUNS["chmm-refit"][0]) else "idle")
    bic_handover.inspect_previous()
    rows = collected()
    running = active()
    state = "active" if bic_handover.busy(LOCK) else "idle"
    bad = sorted(m for m, r in rows.items() if not eligible(r))
    best = leading(rows)
    if CHMM:
        clustered = sum(r["status"]=="clustered" for r in rows.values())
        print("CHMM BIC batch:", state, f"finished={len(rows)}/{len(ORDERS)}",
              f"scored={len(rows)-len(bad)} clustered={clustered} running={running} fallback={bad}")
        if TRACE:
            flagged = sorted(m for m, r in rows.items() if eligible(r) and
                             (r["em_converged"] != "TRUE" or int(r["admm_unconverged"])))
            print(f"Selected fits with incomplete EM or ADMM convergence: {flagged}")
    else:
        print("BIC batch:", state, f"finished={len(rows)}/{len(ORDERS)} converged={len(rows)-len(bad)}",
              f"running={running} nonconverged={bad}")
    for m in running:
        if TWO_MARKS:
            base = DEST / "hmm" / f"M{m}"
            phase = "CHMM" if (base / "summary.tsv").is_file() else "HMM"
            trace = base / "hmm_iterations.tsv"
            if phase == "HMM" and trace.is_file():
                phase += " EM=" + trace.read_text().strip().splitlines()[-1].split("\t")[1]
            print(f"  M={m} {phase} log={LOGS}/M{m}.log")
            continue
        if CHMM:
            print(f"  M={m} log={LOGS}/M{m}.log")
            continue
        f = folder(m) / "hmm_iterations.tsv"
        it = f.read_text().strip().splitlines()[-1].split("\t")[1] if f.is_file() else "starting"
        print(f"  M={m} EM={it} log={LOGS}/M{m}.log")
    if best:
        label = "Selected" if len(rows)==len(ORDERS) and (CHMM or not bad) else "Provisional"
        print(f"{label} M={best['M']} BIC={best[SCORE]}")
    elif CHMM and rows:
        print("No positive lambda selected among completed orders.")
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
    if not (download.DATA/"ready.rds").exists() and not (HMM_DEST/"ready.rds").exists():
        if TWO_MARKS:
            raise RuntimeError("Missing the original 225-track ready.rds. No stop or new fits.")
        if CHMM:
            raise RuntimeError("Missing the packed HMM input. No rebuild or HMM refit.")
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
                        detail = row["status"] if CHMM else f"converged={row['converged']}"
                        log(f"{len(rows)}/{len(ORDERS)} M={m} BIC={row[SCORE]} {detail}")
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
        log(f"Stopped. Resume with bic.sh {MODE} start." if CHMM else "Stopped. Resume with bic.sh start.")
        return 130
    rows = collected()
    final = publish(rows)
    if (CHMM and rows) or leading(rows):
        subprocess.run(["Rscript",SCRIPT,"plot"], stdin=subprocess.DEVNULL, check=True)
    if not final or failures:
        log(f"INCOMPLETE: {len(rows)}/{len(ORDERS)} fits, failures={len(failures)}. Check bic.tsv and failures.tsv.")
        return 1
    best = leading(rows)
    if CHMM:
        scored = sum(eligible(row) for row in rows.values())
        log(f"CHMM scores={scored} HMM returns={len(rows)-scored}")
        if not best:
            log("DONE. No positive lambda selected. No CHMM minimum.")
            return 0
    log(f"DONE {len(rows)}/{len(ORDERS)}. Minimum BIC at M={best['M']} BIC={best[SCORE]}")
    if int(best["M"]) in (min(ORDERS),max(ORDERS)):
        log("Minimum is at the search boundary. Interpret within the tested range.")
    return 0


def batch_busy(base):
    # Other sweeps may have workers outside this run's four orders.
    return bool(bic_handover.busy(base / ".batch.lock") or
                any(bic_handover.busy(base / f"M{m}/.fit.lock") for m in ALL_ORDERS))


def check_other_batches(allow_refit=False):
    for mode, (name, _) in RUNS.items():
        if mode == MODE or (TWO_MARKS and allow_refit and mode == "chmm-refit"):
            continue
        other = HMM_DEST if mode == "hmm" else ROOT / "results" / name
        if batch_busy(other):
            raise RuntimeError(f"Another BIC batch is active in {other}. No new launch.")


def stop_refit():
    # The running controller already watches its own .stop file and reaps its
    # own children. Never use the legacy HMM handover or kill a PID here.
    refit = ROOT / "results" / RUNS["chmm-refit"][0]
    if bic_handover.busy(refit / ".batch.lock"):
        (refit / ".stop").touch()
        log("Requested stop of chmm-refit only. Waiting for its controller and workers.")
    deadline = time.monotonic() + 180
    while batch_busy(refit):
        if stopping or STOP.is_file():
            return
        if time.monotonic() >= deadline:
            raise RuntimeError("chmm-refit still holds locks. No forced kill or new fits.")
        time.sleep(2)
    log("chmm-refit is idle.")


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
            log("Stop requested. Unfinished orders restart from saved HMMs." if CHMM else
                "BIC stop requested. Current uncheckpointed EM steps may be lost.")
        else:
            log("No BIC controller is active.")
        return 0
    if action not in ("start","switch","check") or (CHMM and not TWO_MARKS and action=="switch"):
        raise SystemExit("Use bic.sh")
    DEST.mkdir(parents=True,exist_ok=True)
    LOGS.mkdir(parents=True,exist_ok=True)
    with LOCK.open("a+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            log("BIC batch is already active. No action.")
            return 0
        check_other_batches(allow_refit=action in ("switch","check"))
        if active():
            raise RuntimeError("A BIC worker is still active. No new launch.")
        STOP.unlink(missing_ok=True)
        signal.signal(signal.SIGTERM, request_stop)
        signal.signal(signal.SIGINT, request_stop)
        with tempfile.TemporaryDirectory(prefix="lcl_bic_") as tmp:
            caches = [str(Path(tmp) / str(i)) for i in range(JOBS)]
            for path in caches:
                Path(path).mkdir()
            if TWO_MARKS:
                log("Checking H3K27ac + H3K4me1, seeds and R engine before any stop.")
            else:
                log("Checking saved HMMs and R engine." if CHMM else "Checking inputs and R engine before handover.")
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
                if CHMM:
                    if any(bic_handover.inspect_previous()):
                        raise RuntimeError("Previous analyses still running. No stop or new fits.")
                    if TWO_MARKS and action=="switch":
                        check_other_batches(allow_refit=True)
                        if stopping or STOP.is_file():
                            return 130
                        stop_refit()
                        if stopping or STOP.is_file():
                            return 130
                        check_other_batches()
                        if any(bic_handover.inspect_previous()):
                            raise RuntimeError("Another analysis started during handover. No new fits.")
                else:
                    bic_handover.handover(stop_old=(action=="switch"))
            else:
                log("All orders already fitted. No previous jobs stopped.")
            return schedule(rows, caches)


if __name__ == "__main__":
    try:
        sys.exit(main(sys.argv[2] if CHMM else sys.argv[1]))
    except Exception as exc:
        log("ERROR", exc)
        raise
