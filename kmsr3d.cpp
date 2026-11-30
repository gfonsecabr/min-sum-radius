// kmsr3d.cpp -- the recursive split algorithm (paper, Algorithm 1) for
// k-MinSumRadius in R^3: the three-dimensional counterpart of kmsr.cpp.
//
// The search, the memoisation and the pruning are those of kmsr.cpp (see the
// comments there); only the geometry differs.  pgl is planar, so the ball
// predicates are written here, and pgl::BigInt is used only for the
// support-set predicates whose degree exceeds int128.
//
// Exact combinatorics, floating costs.  Input coordinates are integers with
// |x|,|y|,|z| <= 2^18, so coordinate differences are below Delta = 2^19.  A
// ball is the smallest ball through 1..4 affinely independent input points
// a = p_0, p_1, ..., and its centre is a + X/den for an integer vector X and
// an integer den > 0.  Containment (a floating-point filter with an exact
// int128 fallback), boundary tests, support-set selection and the order along
// a split direction with its ties are exact.  Only the radii, i.e. the costs,
// and the lower bounds derived from them are doubles.
//
// Base case: the elementary version of the main theorem.  Prefix radii along
// a direction come from one incremental sweep.  When the new point falls
// outside the current ball, it is on the boundary of the new MEB (Welzl's
// lemma), and the sweep recomputes the MEB of the prefix with Welzl's
// algorithm, keeping that point fixed and taking the defining points of the
// previous ball first.  Unlike kmsr.cpp, the sweep does not maintain the
// convex hull of the prefix; instead it skips the points inside a shrunk
// earlier ball while the new ball contains that ball (see prefixRadii).  A
// recomputation takes expected time linear in the number of points not
// skipped.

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

using i128 = pgl::int128;
using Big = pgl::BigInt;

constexpr int KMAX = 12;
constexpr long long COORD_MAX = 1 << 18;
// The sweeps split off deep points once there are this many candidates (see
// prefixRadii); tests compile with a small value, or a huge one to disable it.
#ifndef MIN_SPLIT
#define MIN_SPLIT 64
#endif

struct Pt {
    int x, y, z;
};

struct Vec {
    i128 x, y, z;
};

Vec sub(const Pt& p, const Pt& q) { return {i128(p.x) - q.x, i128(p.y) - q.y, i128(p.z) - q.z}; }
Vec cross(const Vec& u, const Vec& v) {
    return {u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x};
}
i128 dot(const Vec& u, const Vec& v) { return u.x * v.x + u.y * v.y + u.z * v.z; }
int sign(i128 x) { return (x > 0) - (x < 0); }
// x rounded to double with relative error below 2^-52; faster than the
// correctly rounded conversion, which is kept for the sort keys.
double approxDouble(i128 x) {
    const unsigned __int128 u = x < 0 ? -(unsigned __int128)x : x;
    const double d = std::fma(double(uint64_t(u >> 64)), 0x1p64, double(uint64_t(u)));
    return x < 0 ? -d : d;
}
// Sign of u . v for vectors whose products may exceed int128.
int bigDotSign(const Vec& u, const Vec& v) {
    return (Big(u.x) * Big(v.x) + Big(u.y) * Big(v.y) + Big(u.z) * Big(v.z)).sign();
}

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
    int16_t dir = 0;
    int8_t a = 0, b = 0;
    int32_t s = 0;
};

// The defining points of a ball, as indices into the point array.
struct Basis {
    std::array<int32_t, 4> idx{};
    int8_t n = 0;
};

// The smallest ball through the affinely independent points of a basis.  With
// u = p_1 - a, v = p_2 - a, w = p_3 - a, its centre is a + X/den, where
//   1 point:  X = 0, den = 1;
//   2 points: X = u, den = 2;
//   3 points: X = (|u|^2 v - |v|^2 u) x (u x v), den = 2 |u x v|^2;
//   4 points: X = |u|^2 (v x w) + |v|^2 (w x u) + |w|^2 (u x v), den = 2 u.(v x w),
// with the signs of X and den flipped if den < 0.  With differences below
// Delta = 2^19, |X| < 31 Delta^5 < 2^100 and den < 18 Delta^4 < 2^81.
struct Ball {
    Basis b;
    Pt a{};
    Vec X{};
    i128 den = 1;
    double c[3]{}, r2 = 0, rad = 0, err = 0;

    Ball() = default;
    Ball(const std::vector<Pt>& P, const Basis& basis, double scale) : b(basis), a(P[basis.idx[0]]) {
        if (b.n == 2) {
            X = sub(P[b.idx[1]], a);
            den = 2;
        } else if (b.n == 3) {
            const Vec u = sub(P[b.idx[1]], a), v = sub(P[b.idx[2]], a), w = cross(u, v);
            const i128 uu = dot(u, u), vv = dot(v, v);
            X = cross({uu * v.x - vv * u.x, uu * v.y - vv * u.y, uu * v.z - vv * u.z}, w);
            den = 2 * dot(w, w);
        } else if (b.n == 4) {
            const Vec u = sub(P[b.idx[1]], a), v = sub(P[b.idx[2]], a), w = sub(P[b.idx[3]], a);
            const Vec vw = cross(v, w), wu = cross(w, u), uv = cross(u, v);
            const i128 uu = dot(u, u), vv = dot(v, v), ww = dot(w, w);
            X = {uu * vw.x + vv * wu.x + ww * uv.x, uu * vw.y + vv * wu.y + ww * uv.y,
                 uu * vw.z + vv * wu.z + ww * uv.z};
            den = 2 * dot(u, vw);
            if (den < 0) {
                X = {-X.x, -X.y, -X.z};
                den = -den;
            }
        }
        if (den == 0) {
            std::cerr << "internal error: affinely dependent basis\n";
            std::abort();
        }
        const double dd = approxDouble(den), rx = approxDouble(X.x) / dd, ry = approxDouble(X.y) / dd,
                     rz = approxDouble(X.z) / dd;
        c[0] = a.x + rx;
        c[1] = a.y + ry;
        c[2] = a.z + rz;
        r2 = rx * rx + ry * ry + rz * rz;
        rad = std::sqrt(r2);
        // Filter bound.  Let S = scale + rad, where scale bounds |coordinates|.
        // The double centre is within 6 * 2^-53 S of the true one in every
        // coordinate, and |q - centre| <= 2 sqrt(3) S, so |q - c|^2 and r2
        // differ from their true values by less than 2e-14 S^2 in total.
        const double S = scale + rad;
        err = 1e-12 * S * S;
    }

    // den (|q - centre|^2 - rad^2) = den |q - a|^2 - 2 (q - a) . X, exact: it
    // is below 2^121.6 in absolute value (the 3-point case is the largest).
    int side(const Pt& q) const {
        const Vec d = sub(q, a);
        return sign(den * dot(d, d) - 2 * dot(d, X));
    }
    double diff(const Pt& q) const {
        const double dx = q.x - c[0], dy = q.y - c[1], dz = q.z - c[2];
        return dx * dx + dy * dy + dz * dz - r2;
    }
    bool contains(const Pt& q) const {
        const double f = diff(q);
        if (f > err) return false;
        if (f < -err) return true;
        return side(q) <= 0;
    }
    bool onBoundary(const Pt& q) const { return std::abs(diff(q)) <= err && side(q) == 0; }
    // den (q - centre), a positive multiple of q - centre, with |.| < 2^101.
    Vec towards(const Pt& q) const {
        const Vec d = sub(q, a);
        return {den * d.x - X.x, den * d.y - X.y, den * d.z - X.z};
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
    std::array<Basis, 2> cov{};  // the balls of the clustering for budget 2
    int ncov = 0;
    bool exact(int t) const { return lo[t] >= hi[t]; }
    bool satisfies(int t, double tau) const { return t <= budget && (exact(t) || lo[t] >= tau); }
};

struct Stats {
    long long computes = 0, memoHits = 0, sweeps = 0, medRecomputes = 0, coverHits = 0;
    long long fullRecomputes = 0, references = 0;  // in prefixRadii
};

// The balls of an exact optimal 2-clustering of a part, its cost, and how far
// along the sweep order the balls are known to cover.
struct Cover {
    std::array<Ball, 2> d{};
    int n = 0;
    double val = 0;
    int end = 0;
    bool covers(const Pt& p) const {
        for (int i = 0; i < n; ++i)
            if (d[i].contains(p)) return true;
        return false;
    }
};

// Pruning levels, each including the previous one (see the top of kmsr.cpp).
enum class Prune { None, Nested, Bounds, Full, Gaps };

class Solver {
public:
    Solver(std::vector<Pt> points, Prune prune, uint64_t seed)
        : P_(std::move(points)), prune_(prune), rng_(seed) {
        std::mt19937_64 zr(seed ^ 0x5A0B71C5ULL);
        zob_.resize(P_.size());
        loc_.resize(P_.size());
        for (Key& z : zob_) z = {zr(), zr()};
        for (const Pt& p : P_) scale_ = std::max({scale_, std::abs(double(p.x)), std::abs(double(p.y)),
                                                  std::abs(double(p.z))});
        scale_ += 1;
    }

    // OPT_1..OPT_k of the whole set.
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

    Ball med(const std::vector<int>& Q) {
        items_.clear();
        for (int i : Q) items_.push_back({P_[i], i});
        std::shuffle(items_.begin(), items_.end(), rng_);
        return mb(items_.data(), static_cast<int>(items_.size()), Basis{});
    }

    const Stats& stats() const { return st_; }
    size_t memoSize() const { return memo_.size(); }

private:
    struct Dir {
        std::vector<int> ord;          // Q sorted along the direction
        std::vector<char> cut;         // cut[s]: a plane separates ord[s-1] and ord[s]
        std::vector<double> rA, rB;    // radii of ord[0..s) and ord[s..m), INF if not swept
        std::vector<Basis> dA, dB;     // their MEBs, passed to the children
        std::vector<Key> hA;           // hash of ord[0..s)
        std::vector<double> pos;       // position of ord[t] along the unit direction
    };

    std::vector<Pt> P_;
    std::vector<Key> zob_;
    double scale_ = 0;
    uint64_t rs_ = 0x9E3779B97F4A7C15ULL;
    Prune prune_;
    std::mt19937 rng_;
    std::unordered_map<Key, Entry, KeyHash> memo_;
    struct Item {  // a point with its index, stored contiguously for the scans of mb
        Pt p;
        int idx;
    };
    std::vector<Item> items_, cand_, deep_;
    struct Keyed {
        i128 key;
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
    std::vector<Basis> dF_, dB_;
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

    Ball ball(const Basis& b) const { return Ball(P_, b, scale_); }

    // Smallest ball containing the points H[0..n) with the points of R on its
    // boundary (Welzl).  The basis never becomes affinely dependent: a point
    // outside the current ball lies on the boundary of the result, so it is
    // concyclic or cospherical with R, which exact tests exclude for an
    // affinely dependent set.
    Ball mb(const Item* H, int n, Basis R) {
        int i = 0;
        Ball B;
        if (R.n == 0) {  // the MEB of H[0] alone, with nothing forced on the boundary
            if (n == 0) return B;
            B = ball(single(H[i++].idx));
        } else {
            B = ball(R);
            if (R.n == 4) return B;
        }
        for (; i < n; ++i)
            if (!B.contains(H[i].p)) {
                Basis S = R;
                S.idx[S.n++] = H[i].idx;
                B = mb(H, i, S);
            }
        return B;
    }

    // MEB of H and p, given that p lies on its boundary: Welzl's algorithm with
    // p fixed, on the points of the basis `front` followed by H.  Welzl's
    // algorithm is correct in any order, and the defining points of the
    // previous MEB, taken first, make the ball grow to almost its final size
    // early (the move-to-front heuristic).  A point repeated later in the
    // order is never outside the current ball.
    Ball mbFront(const Basis& front, const std::vector<Item>& H, int p) {
        items_.clear();
        for (int t = 0; t < front.n; ++t) items_.push_back({P_[front.idx[t]], front.idx[t]});
        items_.insert(items_.end(), H.begin(), H.end());
        return mb(items_.data(), static_cast<int>(items_.size()), single(p));
    }

    static Basis single(int i) {
        Basis b;
        b.idx[0] = i;
        b.n = 1;
        return b;
    }

    static double dist(const double* p, const double* c) {
        const double dx = p[0] - c[0], dy = p[1] - c[1], dz = p[2] - c[2];
        return std::sqrt(dx * dx + dy * dy + dz * dz);
    }
    static double dist(const Pt& p, const double* c) {
        const double q[3] = {double(p.x), double(p.y), double(p.z)};
        return dist(q, c);
    }

    // Rounding errors of the double centres, radii and distances are below
    // 1e-13 (scale + radius) (see Ball), far below this margin.
    double tol(const Ball& D) const { return 1e-9 * (scale_ + D.rad); }

    uint64_t fastRandom() {  // xorshift64
        rs_ ^= rs_ << 13;
        rs_ ^= rs_ >> 7;
        rs_ ^= rs_ << 17;
        return rs_;
    }

    // Whether the centre of D is the midpoint of P_[s] and P_[t]:
    // 2 X = den (s + t - 2a).
    bool antipodal(const Ball& D, int s, int t) const {
        const Vec u = sub(P_[s], D.a), v = sub(P_[t], D.a);
        return 2 * D.X.x == D.den * (u.x + v.x) && 2 * D.X.y == D.den * (u.y + v.y) &&
               2 * D.X.z == D.den * (u.z + v.z);
    }

    // Whether the centre o of D lies in the closed triangle s t u.  With
    // n = (t - s) x (u - s) and o - p = -towards(p) / den: o is in its plane
    // iff n . towards(s) = 0, and on the inner side of edge pq iff
    // ((q - p) x (o - p)) . n >= 0, i.e. towards(p) . (n x (q - p)) <= 0.
    bool centreInTriangle(const Ball& D, int s, int t, int u) const {
        const Vec n = cross(sub(P_[t], P_[s]), sub(P_[u], P_[s]));
        if (n.x == 0 && n.y == 0 && n.z == 0) return false;
        if (bigDotSign(n, D.towards(P_[s])) != 0) return false;
        const std::array<int, 3> c{s, t, u};
        for (int e = 0; e < 3; ++e) {
            const int p = c[e], q = c[(e + 1) % 3];
            if (bigDotSign(D.towards(P_[p]), cross(n, sub(P_[q], P_[p]))) > 0) return false;
        }
        return true;
    }

    // Whether the centre o of D lies in the closed tetrahedron s t u w: for
    // every face pqr with opposite vertex x, orient(p, q, r, o) is 0 or has
    // the sign of orient(p, q, r, x).  With n = (q - p) x (r - p),
    // orient(p, q, r, o) = n . (o - p) = -n . towards(p) / den.
    bool centreInTetra(const Ball& D, int s, int t, int u, int w) const {
        const std::array<std::array<int, 4>, 4> faces{{{t, u, w, s}, {s, u, w, t}, {s, t, w, u}, {s, t, u, w}}};
        for (const auto& [p, q, r, x] : faces) {
            const Vec n = cross(sub(P_[q], P_[p]), sub(P_[r], P_[p]));
            const int ref = sign(dot(n, sub(P_[x], P_[p])));
            if (ref == 0) return false;
            const int cen = -bigDotSign(n, D.towards(P_[p]));
            if (cen != 0 && cen != ref) return false;
        }
        return true;
    }

    // A support set (paper, Section 2): points of Q on the boundary of D whose
    // convex hull contains the centre, at most four if one is found.  The
    // smallest such subset of the boundary points B is searched by brute
    // force, pairs first.  For a large B (only on degenerate inputs), the
    // search stops early and returns B itself: every direction to a point of B
    // is a valid split direction, and the Split Lemma applies to a subset of
    // B, so the result is still optimal, only with more directions.
    std::vector<int> supportSet(const std::vector<int>& Q, const Ball& D) const {
        std::vector<int> B;
        for (int i : Q)
            if (D.onBoundary(P_[i])) B.push_back(i);
        std::sort(B.begin(), B.end());  // the result must not depend on the order of Q
        const int nb = static_cast<int>(B.size());
        if (nb <= 2) return B;
        for (int i = 0; i < nb; ++i)
            for (int j = i + 1; j < nb; ++j)
                if (antipodal(D, B[i], B[j])) return {B[i], B[j]};
        if (nb == 3) return B;
        if (nb <= 40)
            for (int i = 0; i < nb; ++i)
                for (int j = i + 1; j < nb; ++j)
                    for (int l = j + 1; l < nb; ++l)
                        if (centreInTriangle(D, B[i], B[j], B[l])) return {B[i], B[j], B[l]};
        if (nb == 4) return B;
        if (nb <= 20)
            for (int i = 0; i < nb; ++i)
                for (int j = i + 1; j < nb; ++j)
                    for (int l = j + 1; l < nb; ++l)
                        for (int h = l + 1; h < nb; ++h)
                            if (centreInTetra(D, B[i], B[j], B[l], B[h])) return {B[i], B[j], B[l], B[h]};
        if (nb > std::numeric_limits<int16_t>::max()) {
            std::cerr << "too many cospherical points\n";
            std::exit(2);
        }
        return B;
    }

    // r[s] = radius of the MEB of ord[0..s), for s = 0..m, and the MEB itself
    // in (*bases)[s] if bases is given.  The sweep stops after the first s with
    // r[s] >= limit; the later radii are left at INF.  Returns the last s swept.
    //
    // The prefix is split into deep points, which lie in the reference ball
    // with centre ref and radius inner, and candidates (cand_, in uniformly
    // random order: each new point is swapped with a random position).  The
    // current MEB D has its defining points among the candidates, so
    // D = MEB(cand_).  When a new point p falls outside D, it is on the
    // boundary of the new MEB (Welzl's lemma), and Welzl's algorithm with p
    // fixed gives the MEB E of the candidates and p.  If E contains the
    // reference ball, it contains the deep points too, so E is the MEB of the
    // prefix.  Otherwise the MEB is recomputed from the whole prefix, and the
    // reference ball becomes the current MEB shrunk by the factor 1 - SHELL.
    // So it does when the radius has grown by the factor GROW.  Whenever the
    // candidates have doubled, those in the reference ball become deep.
    int prefixRadii(const std::vector<int>& ord, std::vector<double>& r, std::vector<Basis>* bases, double limit) {
        constexpr double SHELL = 0.25, GROW = 1.25;
        ++st_.sweeps;
        const size_t m = ord.size();
        r.assign(m + 1, INF);
        r[0] = 0;
        if (bases) bases->resize(m + 1);
        cand_.clear();
        deep_.clear();
        Ball D;
        double ref[3] = {0, 0, 0}, inner = -INF, refRad = 0;
        size_t splitAt = MIN_SPLIT;
        // Moves the candidates in the reference ball to deep_; a subsequence
        // of a random permutation is a random permutation.
        auto split = [&]() {
            size_t w = 0;
            const double in2 = inner > 0 ? inner * inner : -1;
            for (const Item& x : cand_) {
                const double dx = x.p.x - ref[0], dy = x.p.y - ref[1], dz = x.p.z - ref[2];
                if (dx * dx + dy * dy + dz * dz < in2) deep_.push_back(x);
                else cand_[w++] = x;
            }
            cand_.resize(w);
            splitAt = std::max<size_t>(MIN_SPLIT, 2 * w);
        };
        auto merge = [&]() {
            cand_.insert(cand_.end(), deep_.begin(), deep_.end());
            deep_.clear();
            for (size_t t = cand_.size(); t > 1; --t) std::swap(cand_[t - 1], cand_[fastRandom() % t]);
        };
        auto reference = [&]() {
            ++st_.references;
            std::copy(D.c, D.c + 3, ref);
            refRad = D.rad;
            inner = (1 - SHELL) * D.rad - tol(D);
            split();
        };
        for (size_t i = 0; i < m; ++i) {
            const Item x{P_[ord[i]], ord[i]};
            if (i == 0) {
                D = ball(single(x.idx));
            } else if (!D.contains(x.p)) {
                ++st_.medRecomputes;
                const Basis old = D.b;
                D = mbFront(old, cand_, x.idx);
                if (!deep_.empty() && !(dist(ref, D.c) + inner + tol(D) <= D.rad)) {
                    ++st_.fullRecomputes;
                    merge();
                    D = mbFront(old, cand_, x.idx);
                    reference();
                }
            }
            cand_.push_back(x);
            std::swap(cand_.back(), cand_[fastRandom() % cand_.size()]);
            if (cand_.size() >= splitAt) {
                if (D.rad > GROW * refRad) {
                    merge();
                    reference();
                } else {
                    split();
                }
            }
            r[i + 1] = D.rad;
            if (bases) (*bases)[i + 1] = D.b;
            if (D.rad >= limit) return static_cast<int>(i + 1);
        }
        return static_cast<int>(m);
    }

    static double norm(const Vec& v) {
        const double x = approxDouble(v.x), y = approxDouble(v.y), z = approxDouble(v.z);
        return std::sqrt(x * x + y * y + z * z);
    }

    // keys_ = Q with exact int128 projections onto v; with |v| < 2^101 and
    // |p| < sqrt(3) 2^18 they stay below 2^121, and their differences below 2^122.  The double approximation
    // must be a monotone function of the key (see sortExact): the key is
    // shifted right (a floor) until it fits in int64, rounded to double, and
    // scaled back.
    void keysAlong(const std::vector<int>& Q, const Vec& v) {
        const double bound = 1.01 * std::sqrt(3.0) * scale_ * norm(v);
        const int shift = std::max(0, std::ilogb(bound) + 2 - 63);
        keys_.resize(Q.size());
        for (size_t t = 0; t < Q.size(); ++t) {
            const Pt& p = P_[Q[t]];
            const i128 key = p.x * v.x + p.y * v.y + p.z * v.z;
            keys_[t] = {key, std::ldexp(double(int64_t(key >> shift)), shift), Q[t]};
        }
    }

    // Increasing along v, ties broken by index.  Unlike in the plane, the
    // sweep needs no particular order within a tie.
    static bool before(const Keyed& a, const Keyed& b) {
        return a.key < b.key || (a.key == b.key && a.idx < b.idx);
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
    // lies strictly behind ord[t] along v, i.e. a plane orthogonal to v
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
        const double nv = norm(v);
        d.pos.resize(m);
        for (size_t t = 0; t < m; ++t) d.pos[t] = keys_[sorted_[t].t].a / nv;
        d.hA.resize(m + 1);
        for (size_t t = 0; t < m; ++t) d.hA[t + 1] = d.hA[t] ^ zob_[d.ord[t]];
        prefixRadii(d.ord, d.rA, &d.dA, limit);
        std::vector<int> rev(d.ord.rbegin(), d.ord.rend());
        std::vector<double> rr;
        std::vector<Basis> dd;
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
    // are rounded from exact int128 values.
    static double margin(double x) { return 1e-6 + 1e-9 * std::abs(x); }

    // The memoised entry for Q (in any order) with budget at least j that satisfies
    // the cutoffs tau[1..j].  hint, if not null, is a basis of MEB(Q).
    const Entry& fetch(const std::vector<int>& Q, const Key& key, int j, const Values& tau, const Basis* hint) {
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
    // is a basis of MEB(Q).
    Entry compute(const std::vector<int>& Q, int j, const Values& tau, const Basis* hint) {
        ++st_.computes;
        const int m = static_cast<int>(Q.size());
        Entry e;
        e.budget = j;
        const Ball D = hint ? ball(*hint) : med(Q);
        const double r = m <= 1 ? 0.0 : D.rad;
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
        // A single cut for budget 2, with the balls of its two sides.
        auto pair2 = [&](int di, int s, double v, const Basis& A, const Basis& B) {
            if (!(v < e.hi[2])) return;
            update(2, v, {int16_t(di), 1, 1, s});
            e.cov = {A, B};
            e.ncov = 2;
        };
        if (J >= 2) {
            e.cov[0] = D.b;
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
                const Vec v = D.towards(P_[S[di]]);
                keysAlong(Q, v);
                i128 kmin = keys_[0].key, kmax = kmin;
                for (const Keyed& x : keys_) {
                    kmin = std::min(kmin, x.key);
                    kmax = std::max(kmax, x.key);
                }
                const double c = cap(2);
                const double w = 2 * c * norm(v) * (1 + 1e-9) + 4;
                F_.clear();
                B_.clear();
                bool gap = false;  // a point in neither slab: no cut is good enough
                for (int t = 0; t < m; ++t) {
                    const i128& key = keys_[t].key;
                    const bool f = approxDouble(key - kmin) <= w, b = approxDouble(kmax - key) <= w;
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
        for (int q : S) dirs.push_back(makeDir(Q, D.towards(P_[q]), prune_ >= Prune::Full ? capMax : INF));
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
        auto want = [&](double c, double otherLo) { return prune_ >= Prune::Full ? c - otherLo : INF; };

        // Wide gaps (--prune gaps), from the quantitative Split Lemma: a
        // t-clustering of Q of cost sigma < r has, along some support
        // direction, ball gaps of total length >= r - sigma, so one of its at
        // most t-1 gaps, and the gap between consecutive points around it, is
        // wider than (r - cap(t)) / (t-1) whenever sigma < cap(t).  Cuts in
        // narrower gaps are not needed for budget t.  Safety margin for the
        // floating-point positions and radii.
        auto gapOK = [&](const Dir& d, int s, int t) {
            if (prune_ < Prune::Gaps) return true;
            const double thr = (r - cap(t)) / (t - 1);
            const double g = d.pos[s] - d.pos[s - 1];
            return g * (1 + 1e-9) + 1e-9 * (r + std::fabs(d.pos[s])) >= thr;
        };

        // Projection bounds for budgets 2..J-1 of every prefix and suffix
        // along every direction, before any recursion (projBounds uses
        // members that the recursion overwrites).
        const int L = J - 2;
        std::vector<std::vector<double>> projP(nd), projS(nd);
        if (prune_ >= Prune::Bounds) {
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
                lo = std::max(lbB[b], prune_ >= Prune::Bounds ? projS[di][size_t(s) * L + b - 2] : 0.0);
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
                if (prune_ >= Prune::Bounds && en->budget >= 2 && en->exact(2) && en->ncov > 0) {
                    cv.n = en->ncov;
                    for (int i = 0; i < cv.n; ++i) cv.d[i] = ball(en->cov[i]);
                    cv.val = en->hi[2];
                    cv.end = s;
                }
            };

            // Forward sweep: pairs (a, 1) with a >= 2.  The prefixes grow.
            Values run{};
            for (int s = 1; s < m; ++s) {
                if (!d.cut[s]) continue;
                lbA[s] = run;
                if (prune_ >= Prune::Bounds)
                    for (int a = 2; a < J; ++a) lbA[s][a] = std::max(run[a], projP[di][size_t(s) * L + a - 2]);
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
                    if (infoA(s, a, lo, hi)) update(a + 1, hi + y, {int16_t(di), int8_t(a), 1, s});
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
                    update(a + 1, hiA[s][a] + y, {int16_t(di), int8_t(a), 1, s});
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
                            update(a + b, ahi + bhi, {int16_t(di), int8_t(a), int8_t(b), s});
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
        // MEB may have other defining points than the one compute() used, but
        // the same boundary, so the support set and the order are the same.
        const Ball D = med(Q);
        const std::vector<int> S = supportSet(Q, D);
        std::vector<int> ord;
        std::vector<char> cut;
        orderAlong(Q, D.towards(P_[S[c.dir]]), ord, cut);
        std::vector<int> A(ord.begin(), ord.begin() + c.s), B(ord.begin() + c.s, ord.end());
        reconstruct(A, c.a, out);
        reconstruct(B, c.b, out);
    }
};

// ---------------------------------------------------------------- instances

using IPt = std::array<long long, 3>;

std::vector<IPt> generate(const std::string& gen, int n, int k, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::normal_distribution<double> N(0.0, 1.0);
    const double S = 1e5;  // balls and shells reach [-0.4, 1.4] before scaling
    std::vector<IPt> pts;
    auto add = [&](double x, double y, double z) {
        pts.push_back({std::llround(x * S), std::llround(y * S), std::llround(z * S)});
    };
    // A uniform random unit vector.
    auto sphere = [&]() {
        double x, y, z, l;
        do {
            x = N(rng), y = N(rng), z = N(rng);
            l = std::sqrt(x * x + y * y + z * z);
        } while (l == 0);
        return std::array<double, 3>{x / l, y / l, z / l};
    };
    if (gen == "uniform") {
        for (int i = 0; i < n; ++i) add(U(rng), U(rng), U(rng));
    } else if (gen == "balls" || gen == "shells") {
        std::vector<std::array<double, 4>> cs(k);
        for (auto& c : cs) c = {U(rng), U(rng), U(rng), gen == "balls" ? 0.02 + 0.33 * U(rng) : 0.05 + 0.35 * U(rng)};
        for (int i = 0; i < n; ++i) {
            const auto& c = cs[rng() % k];
            const auto d = sphere();
            const double rr = gen == "balls" ? c[3] * std::cbrt(U(rng)) : c[3] * (1 - 0.05 * U(rng));
            add(c[0] + rr * d[0], c[1] + rr * d[1], c[2] + rr * d[2]);
        }
    } else if (gen == "sphere") {
        for (int i = 0; i < n; ++i) {
            const auto d = sphere();
            const double rr = 1 - 0.02 * U(rng);
            add(0.5 + 0.5 * rr * d[0], 0.5 + 0.5 * rr * d[1], 0.5 + 0.5 * rr * d[2]);
        }
    } else if (gen.rfind("grid", 0) == 0) {  // gridG: uniform on {0..G-1}^3, many degeneracies
        const long long G = std::stoll(gen.substr(4));
        for (int i = 0; i < n; ++i)
            pts.push_back({(long long)(rng() % G), (long long)(rng() % G), (long long)(rng() % G)});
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
        IPt p;
        if (!(in >> p[0] >> p[1] >> p[2])) {
            std::cerr << "expected " << n << " points\n";
            std::exit(2);
        }
        pts.push_back(p);
    }
    return pts;
}

void usage() {
    std::cerr <<
        "usage: kmsr3d -k K [FILE | --gen G --n N] [options]\n"
        "  FILE          n, then n lines 'x y z' with integer |x|,|y|,|z| <= 2^18 ('-' = stdin)\n"
        "  --gen G       uniform | balls | shells | sphere | gridG (e.g. grid20), coordinates up to 1.4e5\n"
        "  --n N --seed S\n"
        "  --values      print only OPT_1 .. OPT_k on one line\n"
        "  --prune P     none | nested | bounds | cutoffs (alias full) | gaps (default): pruning level, same result\n"
        "  --no-prune    same as --prune none\n"
        "  --assign FILE write the cluster index of every input point\n";
    std::exit(2);
}

}  // namespace

int main(int argc, char** argv) {
    int k = 0, n = 100;
    uint64_t seed = 1;
    std::string file, gen, assign;
    bool valuesOnly = false;
    Prune prune = Prune::Gaps;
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
    for (const auto& p : input)
        for (long long x : p)
            if (std::llabs(x) > COORD_MAX) {
                std::cerr << "coordinates must satisfy |x|,|y|,|z| <= " << COORD_MAX << "\n";
                return 2;
            }

    // Duplicates change nothing and would break the strict order along a
    // direction, so solve on distinct points.
    std::vector<IPt> distinct = input;
    std::sort(distinct.begin(), distinct.end());
    distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
    std::vector<Pt> pts;
    for (const auto& p : distinct) pts.push_back({int(p[0]), int(p[1]), int(p[2])});

    const auto t0 = std::chrono::steady_clock::now();
    Solver solver(pts, prune, seed);
    const Values opt = solver.solve(k);
    const auto clusters = solver.clustering(k);
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    if (valuesOnly) {
        for (int t = 1; t <= k; ++t) std::printf("%.12f%c", opt[t], t == k ? '\n' : ' ');
        return 0;
    }

    std::printf("n = %zu (%zu distinct), k = %d\n", input.size(), pts.size(), k);
    for (int t = 1; t <= k; ++t) std::printf("OPT_%d = %.12g\n", t, opt[t]);
    const Stats& st = solver.stats();
    std::printf("time %.6f s; calls %lld, memo hits %lld, memo size %zu, sweeps %lld, MED recomputations %lld, "
                "cover hits %lld, full recomputations %lld, references %lld\n",
                secs, st.computes, st.memoHits, solver.memoSize(), st.sweeps, st.medRecomputes, st.coverHits,
                st.fullRecomputes, st.references);
    double sum = 0;
    std::printf("optimal %d-clustering (%zu clusters):\n", k, clusters.size());
    for (const auto& C : clusters) {
        const Ball D = solver.med(C);
        const double r = C.size() == 1 ? 0.0 : D.rad;
        sum += r;
        std::printf("  centre (%.6f, %.6f, %.6f)  radius %.9g  points %zu\n", D.c[0], D.c[1], D.c[2], r, C.size());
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
    return 0;
}
