"""Running-time experiments for ./kmsr on the synthetic families of gen_points.py.

Usage: python3 bench.py [--grid paper|ablation|quick] [--jobs J | --cores C,...] [--reps R] [--seeds S]
                        [--offsets O] [--timeout T] [--variant NAME=FLAGS ...] [--dim 2|3] [-o results.csv]

For every (family, k, C, n, seed), with C = k + offset planted clusters, the
instance is generated once (cached in bench/instances/), and each variant is run
R times; the minimum of kmsr's own wall-clock time is recorded (it excludes
input and output).  A run that exceeds the timeout is recorded as such.

With --jobs J, J runs proceed in parallel, each pinned to its own core (cores
0..J-1, or the cores given by --cores, with taskset; also for J = 1), so every time is
single-threaded.  Parallel runs slow each other down through the shared cache and
clock (run_parallel.sh: about 1.03x for 2, 1.13x for 4 and 1.5x for 12 runs on cores
0..J-1 of a Ryzen 9 9900X), so use few, spread over the core complexes, on an
otherwise idle machine.  The largest runs are started first.

Every row also stores the 1-minute load average before the run, the core, the
host and the date, so that measurements on a busy machine can be recognised.
For the paper, one run at a time (run_paper_1core.sh has all four runs):
    python3 bench.py --grid paper --cores 2 -o results.csv
    python3 bench.py --grid ablation --cores 2 --variant nested='--prune nested' \\
        --variant bounds='--prune bounds' --variant full= -o ablation.csv
and turn the CSV files into LaTeX tables with table.py.

With --dim 3, the instances are the R^3 families of gen_points.py (cached as
instances/3d_*.txt), and the binary is ../kmsr3d:
    python3 bench.py --dim 3 --grid paper3d --offsets 0 --cores 2 -o results3d.csv
"""
import argparse
import csv
import datetime
import multiprocessing
import os
import queue
import re
import socket
import subprocess
import sys
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
KMSR = os.path.join(HERE, "..", "kmsr")
KMSR3D = os.path.join(HERE, "..", "kmsr3d")
INST = os.path.join(HERE, "instances")
sys.path.insert(0, HERE)
import gen_points  # noqa: E402

FAMILIES = ["gaussian", "rings", "squares", "segments"]
FAMILIES3 = ["gaussian", "shells", "cubes", "segments"]


def logrange(lo, hi, per_decade=8):
    """lo, ..., hi, geometrically spaced with per_decade values per factor 10, rounded
    to two significant digits."""
    out, i = [], 0
    while True:
        x = lo * 10 ** (i / per_decade)
        if x > hi * 1.0001:
            return out
        out.append(int(float(f"{x:.2g}")))
        i += 1


GRIDS = {
    # k -> list of n; each k runs with C = k + offset planted clusters (--offsets)
    "paper": {2: logrange(10**4, 10**6), 3: logrange(10**3, 10**5), 4: logrange(10**2, 10**4),
              5: logrange(30, 3000)},
    # the first grid of the paper (results_coarse.csv)
    "coarse": {2: [10**4, 10**5, 10**6], 3: [10**4, 10**5, 10**6], 4: [10**3, 10**4, 10**5],
               6: [10**3, 3000, 10**4]},
    # for comparing pruning levels (--variant), on sizes that the weaker levels finish
    "ablation": {3: [10**4], 4: [10**3], 5: [300]},
    # for the effect of the number of parallel runs (--jobs) on the times
    "parallel": {3: [10**5]},
    # for the wide-gap pruning rule (--prune gaps) against full
    "gaps": {3: [10**4], 4: [10**3, 10**4], 5: [300, 3000]},
    "quick": {2: [10**4, 10**5], 3: [10**3, 10**4], 4: [10**3, 3000], 5: [300]},
    # R^3 (--dim 3): the rows of the runtime table of the paper grid
    "paper3d": {2: [10**4, 10**5, 10**6], 3: [10**3, 10**4, 10**5], 4: [10**2, 10**3, 10**4], 5: [30, 300, 3000]},
    # R^3 (--dim 3): the full paper grid, for the running-time figure
    "paper3d_dense": {2: logrange(10**4, 10**6), 3: logrange(10**3, 10**5), 4: logrange(10**2, 10**4),
                      5: logrange(30, 3000)},
    # the same n for every k, for comparing k and the dimension (--dim 2 and 3)
    "n100": {2: [100], 3: [100], 4: [100], 5: [100]},
    # linearly spaced n for every k, for the running-time figure of the introduction (--dim 2 and 3)
    "intro": {k: list(range(500, 10001, 500)) for k in (2, 3, 4)},
}
FIELDS = ["family", "k", "clusters", "n", "seed", "variant", "status", "time", "opt", "calls", "memo_hits",
          "sweeps", "med_recomputes", "cover_hits", "load1", "core", "host", "date"]


def instance_path(family, n, seed, clusters, dim=2):
    prefix = "3d_" if dim == 3 else ""
    return os.path.join(INST, f"{prefix}{family}_c{clusters}_n{n}_s{seed}.txt")


def instance(family, n, seed, clusters, dim=2):
    path = instance_path(family, n, seed, clusters, dim)
    if not os.path.exists(path):
        pts = gen_points.gen(family, n, seed, clusters, dim=dim)
        with open(path + ".tmp", "w") as f:
            f.write(f"{len(pts)}\n" + "".join(" ".join(map(str, p)) + "\n" for p in pts))
        os.replace(path + ".tmp", path)
    return path


def run_once(kmsr, path, k, flags, timeout, core):
    pin = ["taskset", "-c", str(core)] if core is not None else []
    try:
        out = subprocess.run(pin + [kmsr, "-k", str(k), path] + flags, capture_output=True, text=True,
                             timeout=timeout, check=True).stdout
    except subprocess.TimeoutExpired:
        return None
    m = re.search(r"time (\S+) s; calls (\d+), memo hits (\d+), memo size \d+, sweeps (\d+), "
                  r"MED recomputations (\d+)(?:, cover hits (\d+))?", out)
    opt = re.search(rf"OPT_{k} = (\S+)", out).group(1)
    return {"time": float(m.group(1)), "calls": int(m.group(2)), "memo_hits": int(m.group(3)),
            "sweeps": int(m.group(4)), "med_recomputes": int(m.group(5)),
            "cover_hits": int(m.group(6) or 0), "opt": opt}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--grid", default="quick", choices=GRIDS)
    ap.add_argument("--families", default=None, help="comma-separated (default: the four of the dimension)")
    ap.add_argument("--dim", type=int, default=2, choices=[2, 3])
    ap.add_argument("--ks", default=None, help="comma-separated subset of the grid's k")
    ap.add_argument("--offsets", default="-2,0,2",
                    help="numbers of planted clusters C = k + offset, comma-separated")
    ap.add_argument("--jobs", type=int, default=1, help="parallel runs, each pinned to one core")
    ap.add_argument("--cores", default=None,
                    help="comma-separated cores to pin the runs to (default 0..J-1); sets --jobs")
    ap.add_argument("--reps", type=int, default=1)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--timeout", type=float, default=600)
    ap.add_argument("--variant", action="append", default=None,
                    help="NAME=FLAGS, e.g. 'nested=--prune nested' (default: full=)")
    ap.add_argument("--kmsr", default=None, help="the binary to run (default ../kmsr or ../kmsr3d)")
    ap.add_argument("--stop-after-timeout", action="store_true",
                    help="run the smallest n first, and skip (write no row for) the larger n of an "
                         "instance chain (family, k, C, seed, variant) once it has timed out")
    ap.add_argument("-o", "--output", default=os.path.join(HERE, "results.csv"))
    a = ap.parse_args()
    if a.cores is not None:
        a.jobs = len(a.cores.split(","))
    if a.families is None:
        a.families = ",".join(FAMILIES3 if a.dim == 3 else FAMILIES)
    if a.kmsr is None:
        a.kmsr = KMSR3D if a.dim == 3 else KMSR

    variants = [(v.split("=", 1)[0], v.split("=", 1)[1].split()) for v in (a.variant or ["gaps=--prune gaps"])]
    grid = GRIDS[a.grid]
    ks = sorted(grid) if a.ks is None else [int(x) for x in a.ks.split(",")]
    jobs = [(family, k, C, n, seed, vname, flags)
            for family in a.families.split(",") for k in ks
            for C in [k + int(o) for o in a.offsets.split(",") if k + int(o) >= 1]
            for n in grid[k] for seed in range(1, a.seeds + 1) for vname, flags in variants]
    if a.stop_after_timeout:
        jobs.sort(key=lambda j: (j[3], j[1]))  # smallest first
    else:
        jobs.sort(key=lambda j: (-j[3], -j[1]))  # largest first
    dead = {}  # instance chain -> smallest n that timed out

    # Phase 1: the instances, in parallel.
    os.makedirs(INST, exist_ok=True)
    todo = sorted({(fam, n, seed, C, a.dim) for fam, k, C, n, seed, _, _ in jobs})
    with multiprocessing.Pool(a.jobs) as pool:
        pool.starmap(instance, todo)

    # Phase 2: the runs, each pinned to a free core.
    cores = queue.Queue()
    for c in range(a.jobs) if a.cores is None else map(int, a.cores.split(",")):
        cores.put(c)
    host = socket.gethostname()

    def work(job):
        family, k, C, n, seed, vname, flags = job
        chain = (family, k, C, seed, vname)
        if chain in dead and n > dead[chain]:
            return None
        core = cores.get()
        try:
            load = os.getloadavg()[0]
            date = datetime.datetime.now().isoformat(timespec="seconds")
            best = None
            for _ in range(a.reps):
                r = run_once(a.kmsr, instance_path(family, n, seed, C, a.dim), k, flags, a.timeout, core)
                if r is None:
                    best = None
                    break
                if best is None or r["time"] < best["time"]:
                    best = r
        finally:
            cores.put(core)
        row = {"family": family, "k": k, "clusters": C, "n": n, "seed": seed, "variant": vname,
               "load1": f"{load:.2f}", "core": core, "host": host, "date": date}
        row.update(status="timeout", time=a.timeout) if best is None else row.update(status="ok", **best)
        if best is None:
            dead[chain] = min(n, dead.get(chain, n))
        return row

    new = not os.path.exists(a.output)
    lock = threading.Lock()
    done = 0
    with open(a.output, "a", newline="") as f, ThreadPoolExecutor(a.jobs) as ex:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        if new:
            w.writeheader()
        for fut in as_completed([ex.submit(work, j) for j in jobs]):
            row = fut.result()
            if row is None:
                continue
            with lock:
                w.writerow(row)
                f.flush()
                done += 1
                print(f"[{done}/{len(jobs)}] {row['family']:8s} k={row['k']} C={row['clusters']} n={row['n']:>7} "
                      f"seed={row['seed']} {row['variant']:8s} {row['status']:7s} {row['time']:>9} s  "
                      f"calls={row.get('calls', '-')}  core={row['core']}  load={row['load1']}", flush=True)


if __name__ == "__main__":
    main()
