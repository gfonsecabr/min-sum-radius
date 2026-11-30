"""Cross-check kmsr3d (C++) against the exact subset-DP brute force bruteK3.c.

Usage: python3 check_brute3d.py TRIALS NMAX KMAX SEED
The binary is ./kmsr3d, or $KMSR3D: e.g. a build with -DMIN_SPLIT=2, so that
the sweeps split off deep points already in these small instances.
Random integer instances in R^3: uniform on a large grid (general position),
and on small grids (many coplanar/cospherical points, ties along split
directions, support sets with five or more boundary points).  All five pruning
levels (--prune gaps, the default, and cutoffs, bounds, nested, none) are compared with OPT_1..OPT_k of
the brute force, and the reconstructed clustering must cover all points with
cost OPT_k.
"""
import os, random, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
BRUTE = os.path.join(HERE, "bruteK3")
KMSR = os.environ.get("KMSR3D", os.path.join(HERE, "kmsr3d"))


def run(cmd, text):
    return subprocess.run(cmd, input=text, capture_output=True, text=True, check=True).stdout.split()


def main():
    trials, nmax, kmax, seed = map(int, sys.argv[1:5])
    rng = random.Random(seed)
    grids = [2, 3, 4, 5, 6, 8, 10, 20, 1000, 2**18]
    bad = checked = 0
    for t in range(trials):
        G = rng.choice(grids)
        n = rng.randint(1, nmax)
        k = rng.randint(1, kmax)
        pts = sorted({(rng.randrange(G), rng.randrange(G), rng.randrange(G)) for _ in range(n)})
        n = len(pts)
        body = "\n".join(f"{x} {y} {z}" for x, y, z in pts) + "\n"
        ref = list(map(float, run([BRUTE], f"{k} {n}\n" + body)[:k]))
        for extra in ([], ["--prune", "cutoffs"], ["--prune", "bounds"], ["--prune", "nested"], ["--prune", "none"]):
            got = list(map(float, run([KMSR, "-k", str(k), "-", "--values", "--seed", str(t)] + extra,
                                      f"{n}\n" + body)))
            checked += 1
            if any(abs(a - b) > 1e-7 * max(1.0, b) for a, b in zip(got, ref)):
                bad += 1
                print("MISMATCH", "G", G, "k", k, extra, "got", got, "ref", ref, "pts", pts)
        # The reconstructed clustering must cover every point and cost OPT_k.
        out = subprocess.run([KMSR, "-k", str(k), "-", "--seed", str(t)], input=f"{n}\n" + body,
                             capture_output=True, text=True, check=True).stdout
        total = float(re.search(r"sum of radii (\S+)", out).group(1))
        sizes = sum(map(int, re.findall(r"points (\d+)", out)))
        nclus = int(re.search(r"\((\d+) clusters\)", out).group(1))
        checked += 1
        if abs(total - ref[k - 1]) > 1e-7 * max(1.0, ref[k - 1]) or sizes != n or nclus > k:
            bad += 1
            print("BAD CLUSTERING", "k", k, total, ref[k - 1], sizes, n, nclus, pts)
    print(f"{checked} runs ({trials} instances, n<={nmax}, k<={kmax}), mismatches: {bad}")


if __name__ == "__main__":
    main()
