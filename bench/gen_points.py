"""Synthetic planar point sets for the k-MinSumRadius experiments.

Usage: python3 gen_points.py FAMILY N SEED [--clusters C] [-o FILE]

Writes n, then n lines "x y" with integer coordinates in [0, 10^6], the input
format of ./kmsr.  Duplicates are possible but rare; kmsr removes them.
The output depends only on (FAMILY, N, SEED, C), not on the Python version
(only random.random() is used, which is stable).

Clustered families, used in the paper (C clusters, default 4).  Each cluster has
a centre and an extent R: all its points lie within distance R of the centre.
The extents are uniform in [lo, 1] * Rmax with Rmax = RMAX / sqrt(C), and the
centres are drawn in the square, keeping the disks of radius R inside it, until
every two clusters i, j are at distance at least SEP (R_i + R_j).  With
SEP < 1 the extents of two clusters may overlap.  The clusters have equal
sizes (each point picks one uniformly at random).
  gaussian   Gaussian clusters with deviation R/3, truncated at distance R,
             extents in [0.7, 1] Rmax;
  rings      uniform in annuli with radii 0.85 R and R, extents in [0.5, 1] Rmax;
  squares    uniform in squares with half-diagonal R, rotated at random,
             extents in [0.5, 1] Rmax;
  segments   uniform along segments of half-length R in random directions,
             with Gaussian noise of deviation R/40 across them, truncated at
             distance R, extents in [0.5, 1] Rmax.
Stress tests without cluster structure:
  uniform    uniform in the unit square;
  annulus    uniform in the annulus with radii 0.49 and 0.5 centred in the
             square: almost convex position, the worst case of the base case.

With --dim 3, the points are in R^3, "x y z" with coordinates in [0, 2*10^5]
(the input range of ./kmsr3d), and the families are the analogues in the unit
cube, with Rmax = RMAX / C^(1/3) and every ball of radius R inside the cube:
  gaussian   Gaussian clusters with deviation R/3 in each coordinate, truncated
             at distance R, extents in [0.7, 1] Rmax;
  shells     uniform in spherical shells with radii 0.85 R and R, extents in
             [0.5, 1] Rmax;
  cubes      uniform in cubes with half-diagonal R, rotated at random, extents
             in [0.5, 1] Rmax;
  segments   uniform along segments of half-length R in random directions,
             with Gaussian noise of deviation R/40 in the two directions across
             them, truncated at distance R, extents in [0.5, 1] Rmax;
  uniform    uniform in the unit cube;
  sphere     uniform in the shell with radii 0.49 and 0.5 centred in the cube.
"""
import argparse
import math
import random
import sys

SCALE = 10**6
SCALE3 = 2 * 10**5
RMAX = 0.2   # the largest extent is RMAX / sqrt(C), or RMAX / C^(1/3) in R^3
SEP = 0.75   # centres at distance at least SEP (R_i + R_j): extents may overlap
CLUSTERED = ["gaussian", "rings", "squares", "segments"]
CLUSTERED3 = ["gaussian", "shells", "cubes", "segments"]


def centres(rng, radii, sep=SEP, dim=2):
    """Centres for clusters of the given extents, pairwise at distance at least
    sep (R_i + R_j), with every disk (ball) inside the unit square (cube).  The
    radii are shrunk by 10% after many failed attempts."""
    while True:
        for _ in range(200):
            cs = []
            for R in radii:
                for _ in range(1000):
                    c = tuple(R + (1 - 2 * R) * rng.random() for _ in range(dim))
                    if all(math.dist(c, d) >= sep * (R + S) for d, S in zip(cs, radii)):
                        cs.append(c)
                        break
                else:
                    break
            if len(cs) == len(radii):
                return cs, radii
        radii = [0.9 * R for R in radii]


def gen(family, n, seed, clusters, labels=None, dim=2):
    """The points; if labels is a list, the planted cluster of each point is
    appended to it (clustered families only)."""
    if dim == 3:
        return gen3(family, n, seed, clusters, labels)
    rng = random.Random(f"{family}/{n}/{seed}/{clusters}")
    pts = []

    def add(x, y):
        pts.append((round(x * SCALE), round(y * SCALE)))

    def gauss():  # Box-Muller, so that only rng.random() is used
        u = 1.0 - rng.random()
        return math.sqrt(-2 * math.log(u)) * math.cos(2 * math.pi * rng.random())

    def truncated(sd):  # a Gaussian truncated at 3 sd
        while True:
            g = gauss()
            if abs(g) <= 3:
                return sd * g

    rmax = RMAX / math.sqrt(clusters)
    if family in CLUSTERED:
        lo = {"gaussian": 0.7, "rings": 0.5, "squares": 0.5, "segments": 0.5}[family]
        radii = [(lo + (1 - lo) * rng.random()) * rmax for _ in range(clusters)]
        cs, radii = centres(rng, radii)
        angles = [math.pi * rng.random() for _ in range(clusters)]

        def offset(R, angle):  # a point of the cluster, relative to its centre
            if family == "rings":
                a, r = 2 * math.pi * rng.random(), R * math.sqrt(0.7225 + 0.2775 * rng.random())
                return r * math.cos(a), r * math.sin(a)
            while True:  # rejection keeps the point within distance R
                if family == "squares":
                    h = R / math.sqrt(2)
                    u, v = h * (2 * rng.random() - 1), h * (2 * rng.random() - 1)
                elif family == "segments":
                    u, v = R * (2 * rng.random() - 1), truncated(R / 40)
                else:
                    u, v = truncated(R / 3), truncated(R / 3)
                if u * u + v * v <= R * R:
                    break
            return u * math.cos(angle) - v * math.sin(angle), u * math.sin(angle) + v * math.cos(angle)

        for _ in range(n):
            i = min(int(clusters * rng.random()), clusters - 1)
            if labels is not None:
                labels.append(i)
            u, v = offset(radii[i], angles[i])
            add(cs[i][0] + u, cs[i][1] + v)
    elif family == "uniform":
        for _ in range(n):
            add(rng.random(), rng.random())
    elif family == "annulus":
        for _ in range(n):
            a, r = 2 * math.pi * rng.random(), 0.5 * math.sqrt(1 - 0.0396 * rng.random())
            add(0.5 + r * math.cos(a), 0.5 + r * math.sin(a))
    else:
        sys.exit(f"unknown family {family}")
    return pts


def gen3(family, n, seed, clusters, labels=None):
    """gen() in R^3."""
    rng = random.Random(f"{family}/{n}/{seed}/{clusters}/3d")
    pts = []

    def add(p):
        pts.append(tuple(round(x * SCALE3) for x in p))

    def gauss():  # Box-Muller, so that only rng.random() is used
        u = 1.0 - rng.random()
        return math.sqrt(-2 * math.log(u)) * math.cos(2 * math.pi * rng.random())

    def truncated(sd):  # a Gaussian truncated at 3 sd
        while True:
            g = gauss()
            if abs(g) <= 3:
                return sd * g

    def direction():  # a uniform random unit vector
        while True:
            v = [gauss() for _ in range(3)]
            norm = math.sqrt(sum(x * x for x in v))
            if norm > 1e-12:
                return [x / norm for x in v]

    def rotation():  # a uniform random rotation, from a uniform unit quaternion
        while True:
            q = [gauss() for _ in range(4)]
            norm = math.sqrt(sum(x * x for x in q))
            if norm > 1e-12:
                break
        a, b, c, d = (x / norm for x in q)
        return [[1 - 2 * (c * c + d * d), 2 * (b * c - a * d), 2 * (b * d + a * c)],
                [2 * (b * c + a * d), 1 - 2 * (b * b + d * d), 2 * (c * d - a * b)],
                [2 * (b * d - a * c), 2 * (c * d + a * b), 1 - 2 * (b * b + c * c)]]

    rmax = RMAX / clusters ** (1 / 3)
    if family in CLUSTERED3:
        lo = {"gaussian": 0.7, "shells": 0.5, "cubes": 0.5, "segments": 0.5}[family]
        radii = [(lo + (1 - lo) * rng.random()) * rmax for _ in range(clusters)]
        cs, radii = centres(rng, radii, dim=3)
        rots = [rotation() for _ in range(clusters)]

        def offset(R, rot):  # a point of the cluster, relative to its centre
            if family == "shells":
                r = R * (0.614125 + 0.385875 * rng.random()) ** (1 / 3)  # 0.85^3 = 0.614125
                return [r * x for x in direction()]
            while True:  # rejection keeps the point within distance R
                if family == "cubes":
                    h = R / math.sqrt(3)
                    u = [h * (2 * rng.random() - 1) for _ in range(3)]
                elif family == "segments":
                    u = [R * (2 * rng.random() - 1), truncated(R / 40), truncated(R / 40)]
                else:
                    u = [truncated(R / 3) for _ in range(3)]
                if sum(x * x for x in u) <= R * R:
                    break
            return [sum(rot[i][j] * u[j] for j in range(3)) for i in range(3)]

        for _ in range(n):
            i = min(int(clusters * rng.random()), clusters - 1)
            if labels is not None:
                labels.append(i)
            u = offset(radii[i], rots[i])
            add([cs[i][j] + u[j] for j in range(3)])
    elif family == "uniform":
        for _ in range(n):
            add([rng.random() for _ in range(3)])
    elif family == "sphere":
        for _ in range(n):
            r = 0.5 * (1 - 0.058808 * rng.random()) ** (1 / 3)  # 0.98^3 = 0.941192
            add([0.5 + r * x for x in direction()])
    else:
        sys.exit(f"unknown family {family} in R^3")
    return pts


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("family")
    ap.add_argument("n", type=int)
    ap.add_argument("seed", type=int)
    ap.add_argument("--clusters", type=int, default=4)
    ap.add_argument("--dim", type=int, default=2, choices=[2, 3])
    ap.add_argument("-o", "--output")
    a = ap.parse_args()
    pts = gen(a.family, a.n, a.seed, a.clusters, dim=a.dim)
    text = f"{len(pts)}\n" + "".join(" ".join(map(str, p)) + "\n" for p in pts)
    if a.output:
        with open(a.output, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
