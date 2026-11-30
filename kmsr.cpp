// kmsr.cpp -- the recursive split algorithm (paper, Algorithm 1) for planar
// k-MinSumRadius, on top of the pgl geometry library.
//
// Exact combinatorics, floating costs.  Input coordinates are integers with
// |x|,|y| <= 10^7.  They are doubled internally, so that pgl's
// smallestEnclosingDisk, which halves coordinates for two-point disks, stays
// integral.  Every predicate is then exact: disk containment (a floating-point
// filter with an int128 fallback), boundary tests, orientations, and the order
// along a split direction with its ties.  Only the radii, i.e. the costs, and
// the lower bounds derived from them are doubles.
//
// Base case: the elementary version of the main theorem.  Prefix and suffix
// radii along a direction come from one incremental sweep.  It maintains the
// convex hull of the prefix (Andrew's monotone chain, in the frame of the
// direction) and recomputes the MED of the hull vertices only when the new
// point falls outside the current disk, with Welzl's randomized algorithm.
// This is O(n^2) expected time per direction, which can occur for points in
// convex position, and close to O(n log n) on typical inputs.
//
// On top of Algorithm 1, none of which changes the result:
//  * a call returns OPT_1..OPT_j of its set at once, and results are memoised
//    by a 128-bit Zobrist hash of the subset (prefix hashes cost O(1) each);
//  * branch and bound inside a call (--prune nested).  A recursive call for a
//    part is skipped when a lower bound on the pair already reaches the
//    current best value for that budget.  The bounds are exact radii for
//    budget 1, and otherwise the largest lower bound of a smaller nested part
//    (prefixes in a forward sweep, suffixes in a backward sweep), since OPT is
//    monotone under inclusion;
//  * projection bounds (--prune bounds): the interval bound of projBounds() in
//    each support direction, and reuse of an optimal 2-clustering of a nested
//    part while it covers the new points;
//  * cutoffs (--prune cutoffs, alias full): a call learns which values its
//    parent needs, and below which threshold; it proves the others too large
//    without computing them.  The budget-2 base case then sorts and sweeps
//    only the two ends of the set;
//  * wide gaps (--prune gaps, the default): a call that needs OPT_t(Q) only
//    below a threshold tau tries, for budget t, only the cuts at gaps between
//    consecutive points wider than (r(Q) - tau) / (t-1) (see gapOK).

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "pgl.hpp"

namespace {

using Pt = pgl::Point<int>;
using Disk = pgl::Disk<Pt>;
using i128 = pgl::int128;

constexpr int KMAX = 12;
constexpr long long COORD_MAX = 10'000'000;

struct Vec {
    i128 x, y;
};

struct Key {
    uint64_t lo = 0, hi = 0;
    bool operator==(const Key&) const = default;
    Key operator^(const Key& o) const { return {lo ^ o.lo, hi ^ o.hi}; }
};

struct KeyHash {
    size_t operator()(const Key& k) const { return k.lo ^ (k.hi * 0x9E3779B97F4A7C15ULL); }
};

// How budget t of a set was achieved.  a == 0: one cluster.  a < 0: every point
// is its own cluster (t >= |Q|).  Otherwise: cut at position s of the order
// along support direction dir, budget a for the prefix and b for the suffix.
struct Choice {
    int8_t dir = 0, a = 0, b = 0;
    int32_t s = 0;
};

// Sign of the in-circle determinant of a, b, c and q: positive if q is inside
// the circle through a, b, c when they are counterclockwise.  Coordinates are
// integers below 2^26, so all differences, squares and 2x2 minors below are
// exact in double, and only the last three products and two sums round.  The
// filter uses Shewchuk's error bound for this formula, about 1.1e-15 times the
// permanent, with a margin; when it cannot decide, int128 arithmetic is exact
// (all terms stay below 2^108).
int inCircle(const Pt& a, const Pt& b, const Pt& c, const Pt& q) {
    const double ax = double(a.x()) - q.x(), ay = double(a.y()) - q.y();
    const double bx = double(b.x()) - q.x(), by = double(b.y()) - q.y();
    const double cx = double(c.x()) - q.x(), cy = double(c.y()) - q.y();
    const double al = ax * ax + ay * ay, bl = bx * bx + by * by, cl = cx * cx + cy * cy;
    const double m1 = bx * cy - cx * by, m2 = cx * ay - ax * cy, m3 = ax * by - bx * ay;
    const double det = al * m1 + bl * m2 + cl * m3;
    const double err = 2e-15 * (al * std::abs(m1) + bl * std::abs(m2) + cl * std::abs(m3));
    if (det > err) return 1;
    if (det < -err) return -1;
    const i128 Ax = i128(a.x()) - q.x(), Ay = i128(a.y()) - q.y();
    const i128 Bx = i128(b.x()) - q.x(), By = i128(b.y()) - q.y();
    const i128 Cx = i128(c.x()) - q.x(), Cy = i128(c.y()) - q.y();
    const i128 d = (Ax * Ax + Ay * Ay) * (Bx * Cy - Cx * By) + (Bx * Bx + By * By) * (Cx * Ay - Ax * Cy) +
                   (Cx * Cx + Cy * Cy) * (Ax * By - Bx * Ay);
    return (d > 0) - (d < 0);
}

// The closed disk bounded by the circle through three non-collinear points,
// or the single point a if a = b = c (the only collinear case that occurs).
// Cheaper than pgl's Disk, which canonicalises its points on every copy.
struct Circle {
    Pt a, b, c;
    int o = 0;  // orientation of a, b, c; 0 for a single point
    Circle() = default;
    Circle(const Pt& a_, const Pt& b_, const Pt& c_) : a(a_), b(b_), c(c_) {
        const long long d = (long long)(b.x() - a.x()) * (c.y() - a.y()) - (long long)(b.y() - a.y()) * (c.x() - a.x());
        o = (d > 0) - (d < 0);
    }
    explicit Circle(const Disk& D) : Circle(D.a(), D.b(), D.c()) {}
    Disk disk() const { return Disk(a, b, c); }
    bool contains(const Pt& q) const { return o == 0 ? q == a : o * inCircle(a, b, c, q) >= 0; }
    double radius() const {  // the circumradius, with a as the origin
        if (o == 0) return 0;
        const double bx = double(b.x()) - a.x(), by = double(b.y()) - a.y();
        const double cx = double(c.x()) - a.x(), cy = double(c.y()) - a.y();
        const double bl = bx * bx + by * by, cl = cx * cx + cy * cy, d = 2 * (bx * cy - by * cx);
        return std::hypot((cy * bl - by * cl) / d, (bx * cl - cx * bl) / d);
    }
};

using Values = std::array<double, KMAX + 1>;  // index = budget
constexpr double INF = std::numeric_limits<double>::infinity();

// What is known about OPT_t of a set, for budgets t <= budget:
// lo[t] <= OPT_t <= hi[t], where hi[t] is the cost of the clustering recorded
// by ch[t].  The value is exact when lo[t] >= hi[t].  A call with cutoffs tau
// (see compute) returns, for every t, an exact value or one with lo[t] >= tau[t].
struct Entry {
    int budget = 0;
    Values lo{}, hi{};
    std::array<Choice, KMAX + 1> ch{};
    std::array<Circle, 2> cov{};  // the disks of the clustering for budget 2
    int ncov = 0;
    bool exact(int t) const { return lo[t] >= hi[t]; }
    bool satisfies(int t, double tau) const { return t <= budget && (exact(t) || lo[t] >= tau); }
};

struct Stats {
    long long computes = 0, memoHits = 0, sweeps = 0, medRecomputes = 0, coverHits = 0;
};

// The disks of an exact optimal 2-clustering of a part, its cost, and how far
// along the sweep order the disks are known to cover.
struct Cover {
    std::array<Circle, 2> d{};
    int n = 0;
    double val = 0;
    int end = 0;
    bool covers(const Pt& p) const {
        for (int i = 0; i < n; ++i)
            if (d[i].contains(p)) return true;
        return false;
    }
};

// Pruning levels, each including the previous one (see the top of the file).
enum class Prune { None, Nested, Bounds, Full, Gaps };

// The rules that the levels switch on: nested lower bounds (nested), the
// interval bound and the reuse of 2-clusterings (bounds), cutoffs (cutoffs)
// and wide gaps (gaps).  --disable turns single rules off, for the ablation;
// the cap of the branch and bound stays unless --prune none.
enum Rule { RNested = 1, RIntervals = 2, RReuse = 4, RCutoffs = 8, RGaps = 16 };

int rulesOf(Prune p) {
    int r = 0;
    if (p >= Prune::Nested) r |= RNested;
    if (p >= Prune::Bounds) r |= RIntervals | RReuse;
    if (p >= Prune::Full) r |= RCutoffs;
    if (p >= Prune::Gaps) r |= RGaps;
    return r;
}

class Solver {
public:
    Solver(std::vector<Pt> points, Prune prune, uint64_t seed, int disable = 0)
        : P_(std::move(points)), prune_(prune), rules_(rulesOf(prune) & ~disable), rng_(seed) {
        std::mt19937_64 zr(seed ^ 0x5A0B71C5ULL);
        zob_.resize(P_.size());
        loc_.resize(P_.size());
        for (Key& z : zob_) z = {zr(), zr()};
    }

    // OPT_1..OPT_k of the whole set, in internal (doubled) units.
    Values solve(int k) {
        const std::vector<int> all = everything();
        Values tau;
        tau.fill(INF);
        return fetch(all, hashOf(all), k, tau, nullptr).hi;
    }

    // An optimal clustering with at most k clusters.
    std::vector<std::vector<int>> clustering(int k) {
        std::vector<std::vector<int>> out;
        reconstruct(everything(), k, out);
        return out;
    }

    Disk med(const std::vector<int>& Q) {
        if (Q.size() == 1) return Disk(P_[Q[0]], P_[Q[0]], P_[Q[0]]);
        tmp_.clear();
        for (int i : Q) tmp_.push_back(P_[i]);
        return pgl::smallestEnclosingDisk(tmp_, rng_);
    }

    const Stats& stats() const { return st_; }
    size_t memoSize() const { return memo_.size(); }

private:
    struct Dir {
        std::vector<int> ord;          // Q sorted along the direction
        std::vector<char> cut;         // cut[s]: a line separates ord[s-1] and ord[s]
        std::vector<double> rA, rB;    // radii of ord[0..s) and ord[s..m), INF if not swept
        std::vector<Circle> dA, dB;    // their MEDs, passed to the children
        std::vector<Key> hA;           // hash of ord[0..s)
        std::vector<double> pos;       // position of ord[t] along the unit direction
    };

    std::vector<Pt> P_;
    std::vector<Key> zob_;
    uint64_t rs_ = 0x9E3779B97F4A7C15ULL;
    Prune prune_;
    int rules_;  // the Rule bits in effect
    bool on(int rule) const { return rules_ & rule; }
    std::mt19937 rng_;
    std::unordered_map<Key, Entry, KeyHash> memo_;
    std::vector<Pt> tmp_, lower_, upper_, hull_;
    struct Keyed {
        i128 key, perp;
        double a;  // key rounded to double, a monotone function of key
        int idx;
    };
    std::vector<Keyed> keys_;
    struct Approx {  // keys_[t].a as an unsigned integer with the same order
        uint64_t u;
        int t;
    };
    std::vector<Approx> sorted_, F_, B_, radixTmp_;
    std::vector<int> ordF_, ordB_, loc_, nxt_, prv_;
    std::vector<char> inTop_;
    struct Gap {
        double len;
        int left, right;
        bool operator<(const Gap& o) const { return len < o.len; }
    };
    std::vector<double> rF_, rB_;
    std::vector<Circle> dF_, dB_;
    Stats st_;

    std::vector<int> everything() const {
        std::vector<int> all(P_.size());
        for (size_t i = 0; i < all.size(); ++i) all[i] = static_cast<int>(i);
        return all;
    }

    Key hashOf(const std::vector<int>& Q) const {
        Key h;
        for (int i : Q) h = h ^ zob_[i];
        return h;
    }

    // Integer vector |Dn| (q - c), where c is the centre of D and Dn is twice the
    // signed area of D's three defining points.  The scale |Dn| is the same for
    // every q, so vectors for the same disk can be compared.  With coordinates
    // below 2^26 in absolute value the entries stay below 2^86.
    static Vec towards(const Disk& D, const Pt& q) {
        const i128 ax = i128(D.a().x()) - q.x(), ay = i128(D.a().y()) - q.y();
        const i128 bx = i128(D.b().x()) - q.x(), by = i128(D.b().y()) - q.y();
        const i128 cx = i128(D.c().x()) - q.x(), cy = i128(D.c().y()) - q.y();
        const i128 aa = ax * ax + ay * ay, bb = bx * bx + by * by, cc = cx * cx + cy * cy;
        const i128 dn = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by));
        // c - q = (nx, ny) / dn
        const i128 nx = aa * (by - cy) + bb * (cy - ay) + cc * (ay - by);
        const i128 ny = aa * (cx - bx) + bb * (ax - cx) + cc * (bx - ax);
        if (dn > 0) return {-nx, -ny};
        return {nx, ny};
    }

    // Sign of orient(c, p, r), for points p, r and the centre c of the disk that
    // gave vp = towards(D, p).
    static int orientCentre(const Pt& p, const Vec& vp, const Pt& r) {
        const i128 ux = i128(r.x()) - p.x(), uy = i128(r.y()) - p.y();
        const i128 cr = ux * vp.y - uy * vp.x;  // cross(r - p, vp)
        return cr < 0 ? 1 : (cr > 0 ? -1 : 0);
    }

    // A support set (paper, Section 2): at most three points of Q on the
    // boundary of D whose convex hull contains the centre c.  Take any boundary
    // point p0.  Among the boundary points left of the ray c->p0, take l with
    // the largest angle from p0; to its right, take r with the smallest.  No
    // boundary point lies strictly between l and r, so that gap is at most 180
    // degrees, as c is in the hull of the boundary points.  Then c lies in the
    // triangle p0 l r, or on its edge lr when l and r are antipodal.
    std::vector<int> supportSet(const std::vector<int>& Q, const Disk& D) const {
        std::vector<int> B;
        for (int i : Q)
            if (D.boundaryContains(P_[i])) B.push_back(i);
        if (B.size() <= 2) return B;

        const int p0 = B[0];
        const Vec v0 = towards(D, P_[p0]);
        int l = -1, r = -1;
        for (size_t t = 1; t < B.size(); ++t) {
            const int x = B[t];
            const int side = orientCentre(P_[p0], v0, P_[x]);
            if (side == 0) return {p0, x};  // antipodal
            if (side > 0) {
                if (l < 0 || orientCentre(P_[l], towards(D, P_[l]), P_[x]) > 0) l = x;
            } else {
                if (r < 0 || orientCentre(P_[x], towards(D, P_[x]), P_[r]) > 0) r = x;
            }
        }
        if (l < 0 || r < 0) {
            std::cerr << "internal error: centre not in the hull of the boundary points\n";
            std::abort();
        }
        if (orientCentre(P_[l], towards(D, P_[l]), P_[r]) == 0) return {l, r};
        return {p0, l, r};
    }

    // The disk with diameter pq.  Coordinates are even, so its third defining
    // point is integral.
    static Circle diameterCircle(const Pt& p, const Pt& q) {
        const int mx = (p.x() + q.x()) / 2, my = (p.y() + q.y()) / 2;
        const int rx = (q.x() - p.x()) / 2, ry = (q.y() - p.y()) / 2;
        return Circle(p, q, Pt(mx - ry, my + rx));
    }

    // MED of H, given that p is in H and on its boundary: Welzl's algorithm
    // with p fixed, one level shallower than pgl::smallestEnclosingDisk.  H is
    // shuffled in place.
    Circle medThrough(std::vector<Pt>& H, const Pt& p) {
        for (size_t i = H.size(); i > 1; --i) std::swap(H[i - 1], H[fastRandom() % i]);
        Circle C(p, p, p);
        for (size_t i = 0; i < H.size(); ++i) {
            if (C.contains(H[i])) continue;
            C = diameterCircle(p, H[i]);
            for (size_t t = 0; t < i; ++t)
                if (!C.contains(H[t])) C = Circle(p, H[i], H[t]);  // never collinear: H is
                                                                    // strictly convex
        }
        return C;
    }

    uint64_t fastRandom() {  // xorshift64
        rs_ ^= rs_ << 13;
        rs_ ^= rs_ >> 7;
        rs_ ^= rs_ << 17;
        return rs_;
    }

    // r[s] = radius of the MED of ord[0..s), for s = 0..m, and the MED itself
    // in (*disks)[s] if disks is given.  The sweep stops after the first s with
    // r[s] >= limit; the later radii are left at INF.  Returns the last s swept.
    int prefixRadii(const std::vector<int>& ord, std::vector<double>& r, std::vector<Circle>* disks, double limit) {
        ++st_.sweeps;
        const size_t m = ord.size();
        r.assign(m + 1, INF);
        r[0] = 0;
        if (disks) disks->resize(m + 1);
        lower_.clear();
        upper_.clear();
        Circle D;
        double rad = 0;
        for (size_t i = 0; i < m; ++i) {
            const Pt& p = P_[ord[i]];
            // The order is lexicographic in the frame (v, v-perp), which is a
            // positive rotation and scaling, so orientations are unchanged.
            while (lower_.size() >= 2 &&
                   pgl::orientationSign(lower_[lower_.size() - 2], lower_.back(), p) <= 0)
                lower_.pop_back();
            lower_.push_back(p);
            while (upper_.size() >= 2 &&
                   pgl::orientationSign(upper_[upper_.size() - 2], upper_.back(), p) >= 0)
                upper_.pop_back();
            upper_.push_back(p);

            if (i == 0) {
                D = Circle(p, p, p);
            } else if (!D.contains(p)) {
                // p is now on the boundary of the MED (Welzl's lemma).
                ++st_.medRecomputes;
                hull_.assign(lower_.begin(), lower_.end() - 1);
                if (upper_.size() > 2) hull_.insert(hull_.end(), upper_.begin() + 1, upper_.end() - 1);
                D = medThrough(hull_, p);
                rad = D.radius();
            }
            r[i + 1] = rad;
            if (disks) (*disks)[i + 1] = D;
            if (rad >= limit) return static_cast<int>(i + 1);
        }
        return static_cast<int>(m);
    }

    // keys_ = Q with exact int128 projections onto v and onto v turned a
    // quarter counterclockwise; with |v| < 2^86 and coordinates below 2^26
    // they stay below 2^113.
    void keysAlong(const std::vector<int>& Q, const Vec& v) {
        keys_.resize(Q.size());
        for (size_t t = 0; t < Q.size(); ++t) {
            const Pt& p = P_[Q[t]];
            const i128 key = p.x() * v.x + p.y() * v.y;
            keys_[t] = {key, p.y() * v.x - p.x() * v.y, double(key), Q[t]};
        }
    }

    // Increasing along v, ties broken counterclockwise of v, so that the order
    // is lexicographic in a positive frame, as prefixRadii needs.
    static bool before(const Keyed& a, const Keyed& b) {
        return a.key < b.key || (a.key == b.key && a.perp < b.perp);
    }

    Approx approx(int t) const {
        const uint64_t b = std::bit_cast<uint64_t>(keys_[t].a);
        return {b >> 63 ? ~b : b | (uint64_t(1) << 63), t};
    }

    // Sorts entries of keys_ in the order of before().  Rounding to double is
    // monotone, so sorting by the rounded key and then each run of equal
    // rounded keys exactly gives the exact order.  The first sort is an LSD
    // radix sort on bytes, skipping bytes on which all keys agree.
    void sortExact(std::vector<Approx>& v) {
        const size_t n = v.size();
        if (n <= 64) {
            std::sort(v.begin(), v.end(), [](const Approx& x, const Approx& y) { return x.u < y.u; });
        } else {
            radixTmp_.resize(n);
            Approx *src = v.data(), *dst = radixTmp_.data();
            for (int shift = 0; shift < 64; shift += 8) {
                std::array<size_t, 256> cnt{};
                for (size_t i = 0; i < n; ++i) ++cnt[(src[i].u >> shift) & 255];
                if (cnt[(src[0].u >> shift) & 255] == n) continue;
                size_t sum = 0;
                for (size_t& c : cnt) sum += std::exchange(c, sum);
                for (size_t i = 0; i < n; ++i) dst[cnt[(src[i].u >> shift) & 255]++] = src[i];
                std::swap(src, dst);
            }
            if (src != v.data()) std::copy(src, src + n, v.data());
        }
        for (size_t i = 0, j; i < n; i = j) {
            for (j = i + 1; j < n && v[j].u == v[i].u; ++j) {}
            if (j - i > 1)
                std::sort(v.begin() + i, v.begin() + j,
                          [&](const Approx& x, const Approx& y) { return before(keys_[x.t], keys_[y.t]); });
        }
    }

    // Q in the order of before() (in sorted_), and cut[t]: whether ord[t-1]
    // lies strictly behind ord[t] along v, i.e. a line orthogonal to v
    // separates them.
    void orderAlong(const std::vector<int>& Q, const Vec& v, std::vector<int>& ord, std::vector<char>& cut) {
        keysAlong(Q, v);
        sorted_.resize(Q.size());
        for (size_t t = 0; t < Q.size(); ++t) sorted_[t] = approx(int(t));
        sortExact(sorted_);
        ord.resize(Q.size());
        cut.assign(Q.size(), 0);
        for (size_t t = 0; t < Q.size(); ++t) {
            ord[t] = keys_[sorted_[t].t].idx;
            if (t > 0) cut[t] = keys_[sorted_[t - 1].t].key < keys_[sorted_[t].t].key;
        }
    }

    Dir makeDir(const std::vector<int>& Q, const Vec& v, double limit) {
        const size_t m = Q.size();
        Dir d;
        orderAlong(Q, v, d.ord, d.cut);
        const double norm = std::hypot(double(v.x), double(v.y));
        d.pos.resize(m);
        for (size_t t = 0; t < m; ++t) d.pos[t] = keys_[sorted_[t].t].a / norm;
        d.hA.resize(m + 1);
        for (size_t t = 0; t < m; ++t) d.hA[t + 1] = d.hA[t] ^ zob_[d.ord[t]];
        prefixRadii(d.ord, d.rA, &d.dA, limit);
        std::vector<int> rev(d.ord.rbegin(), d.ord.rend());
        std::vector<double> rr;
        std::vector<Circle> dd;
        prefixRadii(rev, rr, &dd, limit);
        d.rB.resize(m + 1);
        d.dB.resize(m + 1);
        for (size_t s = 0; s <= m; ++s) {
            d.rB[s] = rr[m - s];
            d.dB[s] = dd[m - s];
        }
        return d;
    }

    // Interval bound: fix a clustering of X into a balls with radii
    // r_1..r_a, each containing a point of X.  The union of their projections
    // onto a line covers the projection of X, has at most a-1 gaps, and each
    // gap lies in a different gap between consecutive points of X.  The
    // projections have total length 2 (r_1+...+r_a), so OPT_a(X) is at least
    // (extent - G) / 2, where G is the sum of the a-1 largest gaps of X.
    //
    // seq is a permutation of the ranks 0..m-1 along a direction, and pos[r]
    // the position of rank r.  For every size, and X = {seq[0..size)}, this
    // raises out[i*L + a-2], a = 2..L+1, to the bound for X, where i = size,
    // or i = m - size if suffix (then seq is a sweep order reversed, and X is
    // the suffix that starts at i).  X shrinks from all ranks by deletions
    // from a linked list.
    void projBounds(const std::vector<int>& seq, const std::vector<double>& pos, int L, bool suffix,
                    std::vector<double>& out) {
        const int m = static_cast<int>(seq.size());
        // The current ranks form a linked list; the gap starting at rank r
        // ends at nxt_[r].  top[0..nt) holds the min(L, size-1) largest
        // current gaps, in decreasing order, and inTop_ flags their left ends.
        // A merge only replaces gaps by a larger one, so top stays correct,
        // except when a gap of top disappears without a replacement; then
        // the list is scanned again.
        nxt_.resize(m);
        prv_.resize(m);
        inTop_.assign(m, 0);
        for (int r = 0; r < m; ++r) {
            nxt_[r] = r + 1 < m ? r + 1 : -1;
            prv_[r] = r - 1;
        }
        std::array<Gap, KMAX> top;
        int nt = 0, head = 0, tail = m - 1;
        auto insert = [&](const Gap& g) {
            if (nt == L && !(top[L - 1] < g)) return;
            if (nt == L) inTop_[top[--nt].left] = 0;
            int i = nt++;
            for (; i > 0 && top[i - 1] < g; --i) top[i] = top[i - 1];
            top[i] = g;
            inTop_[g.left] = 1;
        };
        auto drop = [&](int left) {
            if (left < 0 || !inTop_[left]) return;
            inTop_[left] = 0;
            int i = 0;
            while (top[i].left != left) ++i;
            for (; i + 1 < nt; ++i) top[i] = top[i + 1];
            --nt;
        };
        auto rescan = [&]() {
            for (int i = 0; i < nt; ++i) inTop_[top[i].left] = 0;
            nt = 0;
            for (int r = head; nxt_[r] >= 0; r = nxt_[r]) insert({pos[nxt_[r]] - pos[r], r, nxt_[r]});
        };
        rescan();
        for (int size = m; size >= 1; --size) {
            if (nt < std::min(L, size - 1)) rescan();
            // The current set is {seq[0..size)}.
            const size_t i = size_t(suffix ? m - size : size) * L;
            double sum = 0;
            const double extent = pos[tail] - pos[head];
            for (int a = 2; a <= L + 1; ++a) {
                if (a - 2 < nt) sum += top[a - 2].len;
                out[i + a - 2] = std::max(out[i + a - 2], (extent - sum) * 0.5 - margin(extent));
            }
            // Delete seq[size-1].
            const int x = seq[size - 1], p = prv_[x], q = nxt_[x];
            drop(p);
            drop(x);
            if (p >= 0) nxt_[p] = q;
            if (q >= 0) prv_[q] = p;
            if (x == head) head = q;
            if (x == tail) tail = p;
            if (p >= 0 && q >= 0) insert({pos[q] - pos[p], p, q});
        }
    }

    // Lower bounds are lowered by this much for rounding errors: the positions
    // are rounded from exact int128 values of size up to 2^26 |v|.
    static double margin(double x) { return 1e-6 + 1e-9 * std::abs(x); }

    // The memoised entry for Q (sorted) with budget at least j that satisfies
    // the cutoffs tau[1..j].  hint, if not null, is MED(Q).
    const Entry& fetch(const std::vector<int>& Q, const Key& key, int j, const Values& tau, const Circle* hint) {
        Values need = tau;  // cutoffs that the memo does not satisfy yet
        auto it = memo_.find(key);
        if (it != memo_.end()) {
            bool ok = true;
            for (int t = 1; t <= j; ++t) {
                if (it->second.satisfies(t, tau[t])) need[t] = -INF;
                else ok = false;
            }
            if (ok) {
                ++st_.memoHits;
                return it->second;
            }
        }
        Entry e = compute(Q, j, need, hint);
        it = memo_.find(key);  // the recursion may have rehashed memo_
        if (it == memo_.end()) return memo_.emplace(key, std::move(e)).first->second;
        Entry& old = it->second;
        for (int t = 1; t <= j; ++t) {
            const bool better = t > old.budget || e.hi[t] < old.hi[t];
            old.lo[t] = t > old.budget ? e.lo[t] : std::max(old.lo[t], e.lo[t]);
            if (better) {
                old.hi[t] = e.hi[t];
                old.ch[t] = e.ch[t];
                if (t == 2) {
                    old.cov = e.cov;
                    old.ncov = e.ncov;
                }
            }
        }
        old.budget = std::max(old.budget, j);
        return old;
    }

    // lo and hi for budgets 1..budget of the prefix ord[0..s) or the suffix
    // ord[s..m), with cutoffs tau.  The bounds for budgets up to `has` are
    // known already and are only sharpened.  Returns the memo entry, valid
    // until the memo changes.
    const Entry* part(const Dir& d, int s, bool prefix, const Key& total, int budget, const Values& tau, int has,
                      Values& lo, Values& hi) {
        const Key key = prefix ? d.hA[s] : (total ^ d.hA[s]);
        const Entry* e = nullptr;
        auto it = memo_.find(key);
        if (it != memo_.end()) {
            bool ok = true;
            for (int t = 1; t <= budget && ok; ++t) ok = it->second.satisfies(t, tau[t]);
            if (ok) {
                ++st_.memoHits;
                e = &it->second;
            }
        }
        if (!e) {
            std::vector<int> X = prefix ? std::vector<int>(d.ord.begin(), d.ord.begin() + s)
                                        : std::vector<int>(d.ord.begin() + s, d.ord.end());
            std::sort(X.begin(), X.end());
            const bool swept = (prefix ? d.rA[s] : d.rB[s]) < INF;
            e = &fetch(X, key, budget, tau, swept ? &(prefix ? d.dA : d.dB)[s] : nullptr);
        }
        for (int t = 1; t <= budget; ++t) {
            lo[t] = t > has ? e->lo[t] : std::max(lo[t], e->lo[t]);
            hi[t] = t > has ? e->hi[t] : std::min(hi[t], e->hi[t]);
        }
        return e;
    }

    // OPT_1..OPT_j of Q, as an Entry.  A candidate (a split with a division of
    // the budget t) is skipped when a lower bound on its cost reaches
    // cap(t) = min(hi[t], tau[t]).  As hi[t] only decreases, every skipped
    // candidate costs at least min(final hi[t], tau[t]).  So hi[t] is exact if
    // it is below tau[t], and otherwise OPT_t >= tau[t].  hint, if not null,
    // is MED(Q).
    Entry compute(const std::vector<int>& Q, int j, const Values& tau, const Circle* hint) {
        ++st_.computes;
        const int m = static_cast<int>(Q.size());
        Entry e;
        e.budget = j;
        const Disk D = hint ? hint->disk() : med(Q);
        const double r = m <= 1 ? 0.0 : Circle(D).radius();
        for (int t = 1; t <= j; ++t) {
            e.hi[t] = r;
            e.lo[t] = t == 1 ? r : -INF;
        }
        for (int t = std::max(m, 2); t <= j; ++t) {
            e.lo[t] = e.hi[t] = 0;
            e.ch[t].a = -1;
        }
        const int J = std::min(j, m - 1);  // budgets that need work

        auto cap = [&](int t) { return prune_ == Prune::None ? INF : std::min(e.hi[t], tau[t]); };
        auto finish = [&]() {
            for (int t = 2; t <= J; ++t) e.lo[t] = e.hi[t] < tau[t] ? e.hi[t] : tau[t];
            for (int t = J - 1; t >= 1; --t) e.lo[t] = std::max(e.lo[t], e.lo[t + 1]);
            return e;
        };
        auto update = [&](int t, double v, Choice c) {
            for (int u = t; u <= J; ++u)
                if (v < e.hi[u]) {
                    e.hi[u] = v;
                    e.ch[u] = c;
                }
        };
        // A single cut for budget 2, with the disks of its two sides.
        auto pair2 = [&](int di, int s, double v, const Circle& A, const Circle& B) {
            if (!(v < e.hi[2])) return;
            update(2, v, {int8_t(di), 1, 1, s});
            e.cov = {A, B};
            e.ncov = 2;
        };
        if (J >= 2) {
            e.cov[0] = Circle(D);
            e.ncov = 1;
        }
        if (J <= 1) return finish();
        double capMax = -INF;
        for (int t = 2; t <= J; ++t) capMax = std::max(capMax, cap(t));
        if (capMax <= 0) return finish();

        const std::vector<int> S = supportSet(Q, D);
        const int nd = static_cast<int>(S.size());

        if (J == 2) {
            // The best single cut.  A side of radius below c = cap(2) has width
            // below 2c along the direction, so only the slabs of that width at
            // the two ends are sorted, and the sweeps stop at radius c.
            for (int di = 0; di < nd; ++di) {
                const Vec v = towards(D, P_[S[di]]);
                keysAlong(Q, v);
                i128 kmin = keys_[0].key, kmax = kmin;
                for (const Keyed& x : keys_) {
                    kmin = std::min(kmin, x.key);
                    kmax = std::max(kmax, x.key);
                }
                const double c = cap(2);
                const double w = 2 * c * std::hypot(double(v.x), double(v.y)) * (1 + 1e-9) + 4;
                F_.clear();
                B_.clear();
                bool gap = false;  // a point in neither slab: no cut is good enough
                for (int t = 0; t < m; ++t) {
                    const i128& key = keys_[t].key;
                    const bool f = double(key - kmin) <= w, b = double(kmax - key) <= w;
                    if (f) F_.push_back(approx(t));
                    if (b) B_.push_back(approx(t));
                    if (!f && !b) {
                        gap = true;
                        break;
                    }
                }
                if (gap) continue;
                // F_ is a lower set and B_ an upper set of the order: ranks
                // 0..|F|-1 and m-|B|..m-1.
                sortExact(F_);
                sortExact(B_);
                ordF_.clear();
                for (const Approx& x : F_) ordF_.push_back(keys_[x.t].idx);
                ordB_.clear();
                for (auto x = B_.rbegin(); x != B_.rend(); ++x) ordB_.push_back(keys_[x->t].idx);
                const int nf = prefixRadii(ordF_, rF_, &dF_, c);
                const int nb = prefixRadii(ordB_, rB_, &dB_, c);
                const int lowB = m - static_cast<int>(B_.size());
                auto keyAt = [&](int i) -> const i128& {
                    return keys_[i < static_cast<int>(F_.size()) ? F_[i].t : B_[i - lowB].t].key;
                };
                for (int s = std::max(1, m - nb); s <= std::min(nf, m - 1); ++s)
                    if (keyAt(s - 1) < keyAt(s)) pair2(di, s, rF_[s] + rB_[m - s], dF_[s], dB_[m - s]);
            }
            return finish();
        }

        std::vector<Dir> dirs;
        for (int q : S) dirs.push_back(makeDir(Q, towards(D, P_[q]), on(RCutoffs) ? capMax : INF));
        const Key total = dirs[0].hA[m];

        // Budget 2: the pairs (1,1), from all directions first, to get a good
        // upper bound for the pruning below.
        for (int di = 0; di < nd; ++di)
            for (int s = 1; s < m; ++s)
                if (dirs[di].cut[s])
                    pair2(di, s, dirs[di].rA[s] + dirs[di].rB[s], dirs[di].dA[s], dirs[di].dB[s]);

        // The cutoff for a part in a pair: what it must beat for the pair to
        // beat the cap c, given a lower bound for the other part.  In the
        // sweeps, the lower bound of a part also serves all larger nested
        // parts, whose partners are smaller; there the other part is taken
        // as 0, so that a part that fails its cutoff ends the sweep for that
        // budget.
        auto want = [&](double c, double otherLo) { return on(RCutoffs) ? c - otherLo : INF; };

        // Wide gaps (--prune gaps), from the quantitative Split Lemma: a
        // t-clustering of Q of cost sigma < r has, along some support
        // direction, ball gaps of total length >= r - sigma, so one of its at
        // most t-1 gaps, and the gap between consecutive points around it, is
        // wider than (r - cap(t)) / (t-1) whenever sigma < cap(t).  Cuts in
        // narrower gaps are not needed for budget t.  Safety margin for the
        // floating-point positions and radii.
        auto gapOK = [&](const Dir& d, int s, int t) {
            if (!on(RGaps)) return true;
            const double thr = (r - cap(t)) / (t - 1);
            const double g = d.pos[s] - d.pos[s - 1];
            return g * (1 + 1e-9) + 1e-9 * (r + std::fabs(d.pos[s])) >= thr;
        };

        // Projection bounds for budgets 2..J-1 of every prefix and suffix
        // along every direction, before any recursion (projBounds uses
        // members that the recursion overwrites).
        const int L = J - 2;
        std::vector<std::vector<double>> projP(nd), projS(nd);
        if (on(RIntervals)) {
            for (int t = 0; t < m; ++t) loc_[Q[t]] = t;
            std::vector<std::vector<int>> rank(nd, std::vector<int>(m));
            for (int dj = 0; dj < nd; ++dj)
                for (int t = 0; t < m; ++t) rank[dj][loc_[dirs[dj].ord[t]]] = t;
            std::vector<int> seq(m);
            for (int di = 0; di < nd; ++di) {
                projP[di].assign(size_t(m + 1) * L, 0.0);
                projS[di].assign(size_t(m + 1) * L, 0.0);
                for (int dj = 0; dj < nd; ++dj) {
                    for (int t = 0; t < m; ++t) seq[t] = rank[dj][loc_[dirs[di].ord[t]]];
                    projBounds(seq, dirs[dj].pos, L, false, projP[di]);
                    std::reverse(seq.begin(), seq.end());
                    projBounds(seq, dirs[dj].pos, L, true, projS[di]);
                }
            }
        }

        std::vector<Values> loA(m), hiA(m), lbA(m), loB(m), hiB(m);
        std::vector<int> hasA(m), hasB(m);
        Values lbB;
        for (int di = 0; di < nd; ++di) {
            const Dir& d = dirs[di];
            std::fill(hasA.begin(), hasA.end(), 1);
            std::fill(hasB.begin(), hasB.end(), 1);
            // Bounds on OPT_a of the prefix ord[0..s) and OPT_b of the suffix
            // ord[s..m); true if exact.  lbA[s] and lbB are the largest lower
            // bounds of nested smaller prefixes and suffixes, since OPT is
            // monotone under inclusion.  An unswept radius counts as INF: it
            // is at least capMax, so its pairs are skipped.
            auto infoA = [&](int s, int a, double& lo, double& hi) {
                if (a == 1) {
                    lo = hi = d.rA[s];
                    return d.rA[s] < INF;
                }
                if (a >= s) {
                    lo = hi = 0;
                    return true;
                }
                lo = lbA[s][a];
                hi = INF;
                if (a > hasA[s]) return false;
                lo = std::max(lo, loA[s][a]);
                hi = hiA[s][a];
                return lo >= hi;
            };
            auto infoB = [&](int s, int b, double& lo, double& hi) {
                if (b == 1) {
                    lo = hi = d.rB[s];
                    return d.rB[s] < INF;
                }
                if (b >= m - s) {
                    lo = hi = 0;
                    return true;
                }
                lo = std::max(lbB[b], on(RIntervals) ? projS[di][size_t(s) * L + b - 2] : 0.0);
                hi = INF;
                if (b > hasB[s]) return false;
                lo = std::max(lo, loB[s][b]);
                hi = hiB[s][b];
                return lo >= hi;
            };

            // Cover: if the optimal 2-clustering of a smaller nested part also
            // covers the current part, OPT_2 is the same (OPT is monotone).
            Cover cv;
            auto takeCover = [&](const Entry* en, int s) {
                if (on(RReuse) && en->budget >= 2 && en->exact(2) && en->ncov > 0)
                    cv = {en->cov, en->ncov, en->hi[2], s};
            };

            // Forward sweep: pairs (a, 1) with a >= 2.  The prefixes grow.
            Values run{};
            for (int s = 1; s < m; ++s) {
                if (!d.cut[s]) continue;
                if (on(RNested)) lbA[s] = run;
                else lbA[s].fill(0);
                if (on(RIntervals))
                    for (int a = 2; a < J; ++a) lbA[s][a] = std::max(lbA[s][a], projP[di][size_t(s) * L + a - 2]);
                const double y = d.rB[s];
                if (y == INF) continue;
                if (cv.n > 0) {  // cv covers ord[0..cv.end)
                    while (cv.end < s && cv.covers(P_[d.ord[cv.end]])) ++cv.end;
                    if (cv.end < s) {
                        cv.n = 0;
                    } else {
                        loA[s][2] = hiA[s][2] = cv.val;
                        hasA[s] = 2;
                        ++st_.coverHits;
                    }
                }
                Values req;
                req.fill(-INF);
                int need = 1;
                for (int a = 2; a < J; ++a) {
                    double lo, hi;
                    if (infoA(s, a, lo, hi)) update(a + 1, hi + y, {int8_t(di), int8_t(a), 1, s});
                    else if (lo + y < cap(a + 1) && gapOK(d, s, a + 1)) {
                        req[a] = want(cap(a + 1), 0);
                        need = a;
                    }
                }
                if (need >= 2) {
                    takeCover(part(d, s, true, total, need, req, hasA[s], loA[s], hiA[s]), s);
                    hasA[s] = std::max(hasA[s], need);
                }
                for (int a = 2; a <= hasA[s]; ++a) {
                    run[a] = std::max(run[a], loA[s][a]);
                    update(a + 1, hiA[s][a] + y, {int8_t(di), int8_t(a), 1, s});
                }
            }

            // Backward sweep: pairs (a, b) with b >= 2.  The suffixes grow.
            lbB.fill(0);
            cv.n = 0;
            for (int s = m - 1; s >= 1; --s) {
                if (!d.cut[s]) continue;
                if (cv.n > 0) {  // cv covers ord[cv.end..m)
                    while (cv.end > s && cv.covers(P_[d.ord[cv.end - 1]])) --cv.end;
                    if (cv.end > s) {
                        cv.n = 0;
                    } else {
                        loB[s][2] = hiB[s][2] = cv.val;
                        hasB[s] = 2;
                        ++st_.coverHits;
                    }
                }
                Values req;
                req.fill(-INF);
                int need = 1;
                for (int b = 2; b < J; ++b) {
                    double lo, hi;
                    if (infoB(s, b, lo, hi)) continue;
                    double t = -INF;
                    for (int a = 1; a + b <= J; ++a) {
                        double alo, ahi;
                        infoA(s, a, alo, ahi);
                        const double c = cap(a + b);
                        if (alo + lo < c && gapOK(d, s, a + b)) t = std::max(t, want(c, 0));
                    }
                    if (t > -INF) {
                        req[b] = t;
                        need = b;
                    }
                }
                if (need >= 2) {
                    takeCover(part(d, s, false, total, need, req, hasB[s], loB[s], hiB[s]), s);
                    hasB[s] = std::max(hasB[s], need);
                }
                // Evaluate the pairs.  A part that is still too weak for some
                // pair is requested again with that pair's cutoff; after one
                // round every pair is exact or skipped.
                for (int round = 0; round < 3; ++round) {
                    Values reqA, reqB;
                    reqA.fill(-INF);
                    reqB.fill(-INF);
                    int needA = 1, needB = 1;
                    for (int b = 2; b < J; ++b)
                        for (int a = 1; a + b <= J; ++a) {
                            double alo, ahi, blo, bhi;
                            const bool ea = infoA(s, a, alo, ahi), eb = infoB(s, b, blo, bhi);
                            update(a + b, ahi + bhi, {int8_t(di), int8_t(a), int8_t(b), s});
                            if (ea && eb) continue;
                            const double c = cap(a + b);
                            if (alo + blo >= c || !gapOK(d, s, a + b)) continue;
                            if (!ea) {
                                reqA[a] = std::max(reqA[a], want(c, blo));
                                needA = std::max(needA, a);
                            }
                            if (!eb) {
                                reqB[b] = std::max(reqB[b], want(c, alo));
                                needB = std::max(needB, b);
                            }
                        }
                    if (needA < 2 && needB < 2) break;
                    if (needA >= 2) {
                        part(d, s, true, total, std::max(hasA[s], needA), reqA, hasA[s], loA[s], hiA[s]);
                        hasA[s] = std::max(hasA[s], needA);
                    }
                    if (needB >= 2) {
                        part(d, s, false, total, std::max(hasB[s], needB), reqB, hasB[s], loB[s], hiB[s]);
                        hasB[s] = std::max(hasB[s], needB);
                    }
                }
                if (on(RNested))
                    for (int b = 2; b <= hasB[s]; ++b) lbB[b] = std::max(lbB[b], loB[s][b]);
            }
        }
        return finish();
    }

    void reconstruct(const std::vector<int>& Q, int t, std::vector<std::vector<int>>& out) {
        const int m = static_cast<int>(Q.size());
        if (m == 0) return;
        if (t >= m) {
            for (int i : Q) out.push_back({i});
            return;
        }
        // The exact value of a part is at most what its parent used for it,
        // so the parts add up to OPT_t.
        Values tau;
        tau.fill(INF);
        const Choice c = fetch(Q, hashOf(Q), t, tau, nullptr).ch[t];
        if (c.a == 0) {
            out.push_back(Q);
            return;
        }
        if (c.a < 0) {
            for (int i : Q) out.push_back({i});
            return;
        }
        // Redo the deterministic part of compute() to find the cut again.  The
        // MED may have other defining points than the one compute() used, but
        // the same boundary, so the support set and the order are the same.
        const Disk D = med(Q);
        const std::vector<int> S = supportSet(Q, D);
        std::vector<int> ord;
        std::vector<char> cut;
        orderAlong(Q, towards(D, P_[S[c.dir]]), ord, cut);
        std::vector<int> A(ord.begin(), ord.begin() + c.s), B(ord.begin() + c.s, ord.end());
        std::sort(A.begin(), A.end());
        std::sort(B.begin(), B.end());
        reconstruct(A, c.a, out);
        reconstruct(B, c.b, out);
    }
};

// ---------------------------------------------------------------- instances

using IPt = std::pair<long long, long long>;

std::vector<IPt> generate(const std::string& gen, int n, int k, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    const double S = 1e6;
    std::vector<IPt> pts;
    auto add = [&](double x, double y) { pts.push_back({std::llround(x * S), std::llround(y * S)}); };
    if (gen == "uniform") {
        for (int i = 0; i < n; ++i) add(U(rng), U(rng));
    } else if (gen == "disks" || gen == "rings") {
        std::vector<std::array<double, 3>> cs(k);
        for (auto& c : cs) c = {U(rng), U(rng), gen == "disks" ? 0.02 + 0.33 * U(rng) : 0.05 + 0.35 * U(rng)};
        for (int i = 0; i < n; ++i) {
            const auto& c = cs[rng() % k];
            const double a = 2 * M_PI * U(rng);
            const double rr = gen == "disks" ? c[2] * std::sqrt(U(rng)) : c[2] * (1 - 0.05 * U(rng));
            add(c[0] + rr * std::cos(a), c[1] + rr * std::sin(a));
        }
    } else if (gen == "circle") {
        for (int i = 0; i < n; ++i) {
            const double a = 2 * M_PI * U(rng), rr = 1 - 0.02 * U(rng);
            add(0.5 + 0.5 * rr * std::cos(a), 0.5 + 0.5 * rr * std::sin(a));
        }
    } else if (gen.rfind("grid", 0) == 0) {  // gridG: uniform on {0..G-1}^2, many degeneracies
        const long long G = std::stoll(gen.substr(4));
        for (int i = 0; i < n; ++i) pts.push_back({(long long)(rng() % G), (long long)(rng() % G)});
    } else {
        std::cerr << "unknown generator " << gen << "\n";
        std::exit(2);
    }
    return pts;
}

std::vector<IPt> readPoints(std::istream& in) {
    long long n;
    std::vector<IPt> pts;
    if (!(in >> n)) return pts;
    for (long long i = 0; i < n; ++i) {
        long long x, y;
        if (!(in >> x >> y)) {
            std::cerr << "expected " << n << " points\n";
            std::exit(2);
        }
        pts.push_back({x, y});
    }
    return pts;
}

void usage() {
    std::cerr <<
        "usage: kmsr -k K [FILE | --gen G --n N] [options]\n"
        "  FILE          n, then n lines 'x y' with integer |x|,|y| <= 1e7 ('-' = stdin)\n"
        "  --gen G       uniform | disks | rings | circle | gridG (e.g. grid20), coordinates up to 1e6\n"
        "  --n N --seed S\n"
        "  --values      print only OPT_1 .. OPT_k on one line\n"
        "  --prune P     none | nested | bounds | cutoffs (alias full) | gaps (default): pruning level, same result\n"
        "  --no-prune    same as --prune none\n"
        "  --disable L   turn off single pruning rules of the level, comma-separated:\n"
        "                nested, intervals, reuse, cutoffs, gaps (for ablations; same result)\n"
        "  --svg FILE    draw the optimal k-clustering with pgl::Canvas\n"
        "  --assign FILE write the cluster index of every input point\n";
    std::exit(2);
}

}  // namespace

int main(int argc, char** argv) {
    int k = 0, n = 100;
    uint64_t seed = 1;
    std::string file, gen, svg, assign;
    bool valuesOnly = false;
    Prune prune = Prune::Gaps;
    int disable = 0;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) usage();
            return argv[++i];
        };
        if (a == "-k") k = std::stoi(next());
        else if (a == "--gen") gen = next();
        else if (a == "--n") n = std::stoi(next());
        else if (a == "--seed") seed = std::stoull(next());
        else if (a == "--values") valuesOnly = true;
        else if (a == "--no-prune") prune = Prune::None;
        else if (a == "--prune") {
            const std::string p = next();
            if (p == "none") prune = Prune::None;
            else if (p == "nested") prune = Prune::Nested;
            else if (p == "bounds") prune = Prune::Bounds;
            else if (p == "full" || p == "cutoffs") prune = Prune::Full;
            else if (p == "gaps") prune = Prune::Gaps;
            else usage();
        }
        else if (a == "--disable") {
            std::string l = next() + ",";
            for (size_t p; (p = l.find(',')) != std::string::npos; l.erase(0, p + 1)) {
                const std::string r = l.substr(0, p);
                if (r == "nested") disable |= RNested;
                else if (r == "intervals") disable |= RIntervals;
                else if (r == "reuse") disable |= RReuse;
                else if (r == "cutoffs") disable |= RCutoffs;
                else if (r == "gaps") disable |= RGaps;
                else if (!r.empty()) usage();
            }
        }
        else if (a == "--svg") svg = next();
        else if (a == "--assign") assign = next();
        else if (a[0] == '-' && a != "-") usage();
        else file = a;
    }
    if (k < 1 || k > KMAX || (file.empty() == gen.empty())) usage();

    std::vector<IPt> input;
    if (!gen.empty()) input = generate(gen, n, k, seed);
    else if (file == "-") input = readPoints(std::cin);
    else {
        std::ifstream f(file);
        if (!f) {
            std::cerr << "cannot open " << file << "\n";
            return 2;
        }
        input = readPoints(f);
    }
    if (input.empty()) {
        std::cerr << "no points\n";
        return 2;
    }
    for (const auto& [x, y] : input)
        if (std::llabs(x) > COORD_MAX || std::llabs(y) > COORD_MAX) {
            std::cerr << "coordinates must satisfy |x|,|y| <= " << COORD_MAX << "\n";
            return 2;
        }

    // Duplicates change nothing and would break the strict order along a
    // direction, so solve on distinct points.
    std::vector<IPt> distinct = input;
    std::sort(distinct.begin(), distinct.end());
    distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
    std::vector<Pt> pts;
    for (const auto& [x, y] : distinct) pts.emplace_back(int(2 * x), int(2 * y));

    const auto t0 = std::chrono::steady_clock::now();
    Solver solver(pts, prune, seed, disable);
    const Values opt = solver.solve(k);
    const auto clusters = solver.clustering(k);
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    if (valuesOnly) {
        for (int t = 1; t <= k; ++t) std::printf("%.12f%c", opt[t] / 2, t == k ? '\n' : ' ');
        return 0;
    }

    std::printf("n = %zu (%zu distinct), k = %d\n", input.size(), pts.size(), k);
    for (int t = 1; t <= k; ++t) std::printf("OPT_%d = %.12g\n", t, opt[t] / 2);
    const Stats& st = solver.stats();
    std::printf("time %.6f s; calls %lld, memo hits %lld, memo size %zu, sweeps %lld, MED recomputations %lld, "
                "cover hits %lld\n",
                secs, st.computes, st.memoHits, solver.memoSize(), st.sweeps, st.medRecomputes, st.coverHits);
    double sum = 0;
    std::vector<Disk> disks;
    for (const auto& C : clusters) disks.push_back(solver.med(C));
    std::printf("optimal %d-clustering (%zu clusters):\n", k, clusters.size());
    for (size_t c = 0; c < clusters.size(); ++c) {
        const double r = clusters[c].size() == 1 ? 0.0 : disks[c].radius() / 2;
        const auto ctr = disks[c].center<double>();
        sum += r;
        std::printf("  centre (%.6f, %.6f)  radius %.9g  points %zu\n", ctr.x() / 2, ctr.y() / 2, r,
                    clusters[c].size());
    }
    std::printf("sum of radii %.12g\n", sum);

    if (!assign.empty()) {
        std::vector<int> label(pts.size());
        for (size_t c = 0; c < clusters.size(); ++c)
            for (int i : clusters[c]) label[i] = int(c);
        std::ofstream f(assign);
        for (const auto& p : input)
            f << label[std::lower_bound(distinct.begin(), distinct.end(), p) - distinct.begin()] << "\n";
    }

    if (!svg.empty()) {
        static const char* palette[] = {"#2563eb", "#dc2626", "#16a34a", "#9333ea", "#ea580c", "#0891b2",
                                        "#ca8a04", "#db2777", "#4b5563", "#65a30d", "#7c3aed", "#0d9488"};
        pgl::Canvas canvas;
        for (size_t c = 0; c < clusters.size(); ++c) {
            const char* col = palette[c % 12];
            if (clusters[c].size() > 1)
                canvas << pgl::stroke(col) << pgl::fill(col) << pgl::fillOpacity("0.15") << disks[c];
            canvas << pgl::stroke(col) << pgl::fill(col) << pgl::fillOpacity("1");
            for (int i : clusters[c]) canvas << pts[i];
        }
        canvas.writeSVG(svg);
    }
    return 0;
}
