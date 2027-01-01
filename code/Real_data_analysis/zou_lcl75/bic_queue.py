"""Four independent LCL fits at a time. Statistical work stays in the project R functions."""
import csv
import fcntl
from functools import lru_cache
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
    "init": ("zou_lcl75_init", "bic_init.R"),
    "method2": ("zou_lcl75_method2", "bic_method2.R"),
    "method2-101-112": ("zou_lcl75_method2_101_112", "bic_method2_101_112.R"),
}
MODE = sys.argv[1] if len(sys.argv) > 1 and sys.argv[1] in RUNS else "hmm"
CHMM = MODE != "hmm"
TWO_MARKS = MODE == "two-marks"
INIT = MODE == "init"
EXTENDED = MODE == "method2-101-112"
METHOD2 = MODE == "method2" or EXTENDED
TRACE = METHOD2 or MODE in ("chmm-refit", "two-marks", "init")
FEATURES = 150 if TWO_MARKS else 225
RUN, R_FILE = RUNS[MODE]
HMM_DEST = ROOT / "results" / RUNS["hmm"][0]
DEST = ROOT / "results" / RUN
LOGS = ROOT / "logs" / RUN
LOCK = DEST / ".batch.lock"
STOP = DEST / ".stop"
SCRIPT = str(HERE / R_FILE)
ALL_ORDERS = tuple(range(100, 1, -1))
EXTRA_ORDERS = tuple(range(112, 100, -1))
ORDERS = (100, 80, 60, 40) if TWO_MARKS else ALL_ORDERS
INIT_TASKS = tuple((method, m) for m in (100, 80) for method in ("method1", "method2"))
JOBS, THREADS = 4, 22
if INIT:
    ORDERS = INIT_TASKS
elif EXTENDED:
    ORDERS = EXTRA_ORDERS
if INIT or METHOD2:
    setting = "LCL_METHOD2_JOBS" if METHOD2 else "LCL_INIT_JOBS"
    jobs = os.environ.get(setting, "4")
    if jobs not in ("1", "2", "3", "4"):
        raise SystemExit(f"{setting} must be 1, 2, 3 or 4.")
    JOBS = int(jobs)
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
if INIT or METHOD2:
    FIELDS = ("method",) + FIELDS + ("hmm_iterations",)
SCORE = "chmm_BIC" if CHMM else "BIC"
stopping = False


def log(*args):
    print(time.strftime("%F %T"), *args, flush=True)


def job_name(task):
    return f"{task[0]}_M{task[1]}" if INIT else f"M{task}"


def folder(task):
    return DEST / task[0] / f"M{task[1]}" if INIT else DEST / f"M{task}"


def hmm_folder(task):
    if INIT:
        return DEST / task[0] / "hmm" / f"M{task[1]}"
    return (DEST / "hmm" if TWO_MARKS or METHOD2 else HMM_DEST) / f"M{task}"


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


def read_chmm(m, base, source, trace, method=None):
    marker = base / "complete.md5"
    if not marker.is_file():
        return None
    path = base / "summary.tsv"
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != 1 or tuple(rows[0]) != SUMMARY or None in rows[0].values():
        raise ValueError(f"Malformed {path}")
    row = rows[0]
    hmm = hmm_result(m, source)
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
    if trace:
        row.update(refit_stats(base, lam, row))
    if method:
        row.update(method=method, hmm_iterations=hmm["iterations"])
    return row


def result(task):
    if not CHMM:
        return hmm_result(task, folder(task))
    method, m = task if INIT else ("method2" if METHOD2 else None, task)
    return read_chmm(m, folder(task), hmm_folder(task), TRACE, method)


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
    return min(ok, key=lambda r: (float(r[SCORE]),int(r["M"]),r.get("method","")), default=None)


def original_fit(m):
    # Optional, read-only reference. Never use its parameters to start a new fit.
    old = ROOT / "results" / RUNS["chmm"][0]
    keys = [base / "analysis.key" for base in (DEST, HMM_DEST, old)]
    if not all(p.is_file() for p in keys):
        return None
    current, hmm, chmm = [p.read_text().splitlines() for p in keys]
    # Match the packed input and all shared estimation sources. The first four
    # CHMM key lines cover the HMM key, EM_MPLE.R, bic_chmm.R and fit.R.
    if (not hmm or not hmm[0].startswith("input ") or not set(hmm).issubset(current)
            or len(chmm) < 4 or chmm[0].split(" ",1)[0] != hashlib.md5(keys[1].read_bytes()).hexdigest()
            or any("input " + line not in current for line in chmm[1:4])):
        return None
    return read_chmm(m, old / f"M{m}", HMM_DEST / f"M{m}", False, "original")


# A sweep republishes its comparison after each order. The reference is
# read-only for the lifetime of this controller and rechecked on restart.
if METHOD2:
    original_fit = lru_cache(maxsize=None)(original_fit)


def compare_starts(rows):
    fields = ("M","method","hmm_loglik","hmm_gap","hmm_BIC","hmm_iterations",
              "status","lambda","groups","M_minus_G","chmm_loglik","chmm_BIC",
              "em_converged","admm_unconverged")
    report = []
    if METHOD2:
        rows = {("method2", m): r for m, r in rows.items()}
    tasks = tuple(rows) if METHOD2 else INIT_TASKS
    for m in sorted({size for _, size in tasks}):
        available = []
        try:
            reference = original_fit(m)
            if reference:
                available.append(reference)
        except (OSError, ValueError, KeyError, TypeError) as exc:
            log(f"Skipping optional original M={m}: {exc}")
        available.extend(rows[t] for t in tasks if t[1]==m and t in rows)
        if available:
            peak = max(float(r["hmm_loglik"]) for r in available)
            for row in available:
                item = {k: row.get(k,"") for k in fields}
                item["hmm_gap"] = peak - float(row["hmm_loglik"])
                report.append(item)
    write_table("comparison.tsv", fields, report)


def write_scores(rows, final, suffix=""):
    # A lambda=0 return completes an order but contributes no CHMM score.
    best = leading(rows)
    report = []
    for m in sorted(rows, key=(lambda job: (job[1],job[0])) if INIT else None):
        row = rows[m]
        diff = float(row[SCORE]) - float(best[SCORE]) if eligible(row) else ("" if CHMM else "NA")
        report.append(dict(row, delta_BIC=diff))
    write_table(f"bic{suffix}.tsv", FIELDS + ("delta_BIC",), report)
    write_table(f"best{suffix}.tsv", FIELDS, [best] if final and best else [])
    if METHOD2:
        best_hmm = min(rows.values(), key=lambda r: (float(r["hmm_BIC"]), int(r["M"])), default=None)
        keys = ("M","hmm_loglik","hmm_BIC","hmm_iterations")
        write_table(f"best_hmm{suffix}.tsv", keys, [{k: best_hmm[k] for k in keys}] if final else [])


def earlier_method2():
    # Optional read-only comparison. Do not trust an old summary or mix inputs,
    # shared estimation versions, or seed orderings from unrelated runs.
    old = ROOT / "results" / RUNS["method2"][0]
    if not (old / "analysis.key").is_file():
        return None
    current = set((DEST / "analysis.key").read_text().splitlines())
    previous = set((old / "analysis.key").read_text().splitlines())
    seeds = old / "ranked_patterns.tsv"
    seed_line = f"input {hashlib.md5(seeds.read_bytes()).hexdigest()} {seeds.relative_to(ROOT).as_posix()}"
    # The two keys differ only in the extra driver and the signed ranking file.
    common = {line for line in current if not line.endswith(("/ranked_patterns.tsv", "/" + R_FILE))}
    # Header + 99 positive patterns for the old M=100 model.
    prefix = (DEST / "ranked_patterns.tsv").read_text().splitlines()[:100]
    if previous != common | {seed_line} or seeds.read_text().splitlines() != prefix:
        raise ValueError("Method 2 input, code or top 99 patterns differ")
    prior = {}
    for m in ALL_ORDERS:
        r = read_chmm(m, old / f"M{m}", old / "hmm" / f"M{m}", True, "method2")
        if not r:
            raise ValueError(f"Missing Method 2 M{m}")
        prior[m] = r
    return prior


def publish(rows):
    final = len(rows) == len(ORDERS) and (CHMM or all(eligible(r) for r in rows.values()))
    write_scores(rows, final)
    if INIT or METHOD2:
        compare_starts(rows)
    return final


def active():
    return [m for m in ORDERS if bic_handover.busy(folder(m) / ".fit.lock")]


def status():
    if MODE == "chmm-refit":
        print(f"{RUN}: Newton > 1e-10, EM tolerance 1e-6")
    if TWO_MARKS:
        print(f"{RUN}: H3K27ac + H3K4me1, 75 donors, HMM -> CHMM, {JOBS} x {THREADS} threads")
        print("chmm-refit:", "active" if batch_busy(ROOT / "results" / RUNS["chmm-refit"][0]) else "idle")
    if INIT:
        print(f"{RUN}: 225 tracks, method1=run bins, method2=all bins, M=80/100, HMM -> CHMM")
        print("two-marks:", "active" if batch_busy(ROOT / "results" / RUNS["two-marks"][0]) else "idle")
    if METHOD2:
        print(f"{RUN}: 225 tracks, method2=all bins, M={ORDERS[0]}..{ORDERS[-1]}, "
              f"HMM -> CHMM, {JOBS} jobs x {THREADS} threads")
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
        if TWO_MARKS or INIT or METHOD2:
            base = hmm_folder(m)
            phase = "CHMM" if (base / "summary.tsv").is_file() else "HMM"
            trace = base / "hmm_iterations.tsv"
            if phase == "HMM" and trace.is_file():
                phase += " EM=" + trace.read_text().strip().splitlines()[-1].split("\t")[1]
            print(f"  {job_name(m)} {phase} log={LOGS}/{job_name(m)}.log")
            continue
        if CHMM:
            print(f"  M={m} log={LOGS}/M{m}.log")
            continue
        f = folder(m) / "hmm_iterations.tsv"
        it = f.read_text().strip().splitlines()[-1].split("\t")[1] if f.is_file() else "starting"
        print(f"  M={m} EM={it} log={LOGS}/M{m}.log")
    if best:
        label = "Selected" if len(rows)==len(ORDERS) and (CHMM or not bad) else "Provisional"
        method = best["method"] + " " if INIT else ""
        print(f"{label} {method}M={best['M']} BIC={best[SCORE]}")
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
        log(f"WARNING: fewer than {JOBS*THREADS} logical CPUs available. The jobs will share CPUs.")
    download.validate_manifest()
    env = dict(os.environ, LCL_BIC_CACHE=cache)
    env.pop("LCL_BIC_COLUMNS_OK", None)
    if not (download.DATA/"ready.rds").exists() and not (HMM_DEST/"ready.rds").exists():
        if TWO_MARKS or INIT or METHOD2:
            raise RuntimeError("Missing the original 225-track ready.rds. No stop or new fits.")
        if CHMM:
            raise RuntimeError("Missing the packed HMM input. No rebuild or HMM refit.")
        for r in download.TRACKS:
            p = download.DATA / "columns" / (r["feature"] + ".bits")
            if not p.is_file() or download.sha(p) != r["column_sha256"]:
                raise RuntimeError(f"Missing or unverified {p}. Check the previous data/zou_lcl75 input.")
        env["LCL_BIC_COLUMNS_OK"] = "1"
    subprocess.run(["Rscript", SCRIPT, mode], check=True, env=env, stdin=subprocess.DEVNULL)


def launch(task, slot, cache):
    folder(task).mkdir(parents=True, exist_ok=True)
    path = LOGS / f"{job_name(task)}.log"
    args = [task[0], str(task[1])] if INIT else [str(task)]
    cmd = ["flock","-n","-E","73","-F",str(folder(task)/".fit.lock"),
           "Rscript",SCRIPT,"fit",*args]
    with path.open("ab") as f:
        proc = subprocess.Popen(cmd, stdin=subprocess.DEVNULL, stdout=f, stderr=subprocess.STDOUT,
                                env=dict(os.environ, LCL_BIC_CACHE=cache))
    log(f"slot={slot+1} {job_name(task)} PID={proc.pid} log={path}")
    return proc


def request_stop(*_):
    global stopping
    stopping = True


def schedule(rows, caches):
    # Long jobs first. Refill individual slots immediately, with no barrier between waves.
    pending = [m for m in ORDERS if m not in rows]
    live, failures = {}, []
    failure_fields = ("method","M","exit","details") if INIT else ("M","exit","details")
    write_table("failures.tsv", failure_fields, failures)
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
                            raise RuntimeError(f"See {LOGS}/{job_name(m)}.log")
                    except (OSError,ValueError,RuntimeError) as exc:
                        task = dict(method=m[0], M=m[1]) if INIT else dict(M=m)
                        failures.append(dict(task,exit=rc,details=str(exc)))
                        write_table("failures.tsv", failure_fields, failures)
                        log(f"{job_name(m)} failed: {exc}")
                    else:
                        rows[m] = row
                        publish(rows)
                        detail = row["status"] if CHMM else f"converged={row['converged']}"
                        log(f"{len(rows)}/{len(ORDERS)} {job_name(m)} BIC={row[SCORE]} {detail}")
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
    if EXTENDED and final and not failures:
        try:
            prior = earlier_method2()
        except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
            log(f"Cannot verify M=2..100: {exc}")
            prior = None
        if prior:
            write_scores({**prior, **rows}, True, "_2_112")
            log("Verified all 111 Method 2 results. Combined comparison: bic_2_112.tsv")
        else:
            # A previous successful comparison may have lost its source files.
            if (DEST / "bic_2_112.tsv").exists():
                write_scores({}, False, "_2_112")
            log("Keeping only M=101..112 scores. Combined comparison unavailable.")
    if not INIT and ((CHMM and rows) or leading(rows)):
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
    if INIT:
        log(f"DONE {len(rows)}/{len(ORDERS)}. Minimum CHMM BIC: {best['method']} M={best['M']} BIC={best[SCORE]}")
        return 0
    log(f"DONE {len(rows)}/{len(ORDERS)}. Minimum BIC at M={best['M']} BIC={best[SCORE]}")
    if int(best["M"]) in (min(ORDERS),max(ORDERS)):
        log("Minimum is at the search boundary. Interpret within the tested range.")
    return 0


def batch_busy(base):
    # Other sweeps may have workers outside this run's four orders.
    if bic_handover.busy(base / ".batch.lock"):
        return True
    if base.name == RUNS["init"][0]:
        return any(bic_handover.busy(base / method / f"M{m}/.fit.lock")
                   for method, m in INIT_TASKS)
    return any(bic_handover.busy(base / f"M{m}/.fit.lock") for m in ALL_ORDERS + EXTRA_ORDERS)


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
    allowed = {"start","check"}
    if not CHMM or TWO_MARKS:
        allowed.add("switch")
    if INIT:
        allowed.add("after-two-marks")
    if action not in allowed:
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
        if INIT and action == "after-two-marks":
            # Wait for the existing controller and its workers without stopping them.
            other = ROOT / "results" / RUNS["two-marks"][0]
            if batch_busy(other):
                log("Waiting for two-marks to release its controller and worker locks. No stop requested.")
                while batch_busy(other):
                    if stopping or STOP.is_file():
                        return 130
                    time.sleep(5)
                if stopping or STOP.is_file():
                    return 130
        check_other_batches(allow_refit=action in ("switch","check"))
        with tempfile.TemporaryDirectory(prefix="lcl_bic_") as tmp:
            caches = [str(Path(tmp) / str(i)) for i in range(JOBS)]
            for path in caches:
                Path(path).mkdir()
            if INIT:
                log("Checking all 225 tracks and the four independent HMM starts.")
            elif EXTENDED:
                log("Checking 225 tracks and Method 2, M=112..101. No pilot imports.")
            elif METHOD2:
                log("Checking 225 tracks and Method 2, M=100..2. Checking prior M100/M80 for reuse.")
            elif TWO_MARKS:
                log("Checking H3K27ac + H3K4me1, seeds and R engine before any stop.")
            else:
                log("Checking saved HMMs and R engine." if CHMM else "Checking inputs and R engine before handover.")
            preflight("check" if action=="check" else "prepare", caches[0])
            rows = collected()
            if action=="check":
                status()
                log("Checks passed. No previous jobs stopped.")
                return 0
            if METHOD2:
                log(f"Verified {len(rows)}/{len(ORDERS)} completed orders, {len(ORDERS)-len(rows)} pending.")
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
