// Exact brute force for k-MinSumRadius on small point sets in R^3 (n<=16).
// Input: k n, then n lines "x y z" (integers, |x|,|y|,|z| <= 2^18).  Output:
// OPT_1..OPT_k of the full set.
//
// Independent of Welzl's algorithm: the MEB of a subset S is the smallest of
// the balls through at most four affinely independent points of S that
// contain S.  Every such ball contains S, and the MEB is one of them (through
// a minimal subset of its boundary points whose hull contains the centre).
// Containment is exact (int128, as in cpp/kmsr3d.cpp); radii are doubles.
// OPT_j(S) for j=1..k by submask DP, as in bruteK.c.
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
typedef __int128 i128;
typedef struct { i128 x, y, z; } V;
static long long P[16][3];
static V sub(int p, int q) { V v = {P[p][0] - P[q][0], P[p][1] - P[q][1], P[p][2] - P[q][2]}; return v; }
static V cross(V u, V v) { V w = {u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x}; return w; }
static i128 dot(V u, V v) { return u.x * v.x + u.y * v.y + u.z * v.z; }
typedef struct { int R, C; double r; } Ball;
static int cmp(const void* a, const void* b) {
    double x = ((const Ball*)a)->r, y = ((const Ball*)b)->r;
    return (x > y) - (x < y);
}
// The ball through the points of R (bit mask) with centre a + X/den, or 0 if
// R is affinely dependent.
static int ball(int* idx, int m, V* X, i128* den) {
    int a = idx[0];
    V z = {0, 0, 0};
    *X = z;
    *den = 1;
    if (m == 2) { *X = sub(idx[1], a); *den = 2; }
    if (m == 3) {
        V u = sub(idx[1], a), v = sub(idx[2], a), w = cross(u, v);
        i128 uu = dot(u, u), vv = dot(v, v);
        V t = {uu * v.x - vv * u.x, uu * v.y - vv * u.y, uu * v.z - vv * u.z};
        *X = cross(t, w);
        *den = 2 * dot(w, w);
    }
    if (m == 4) {
        V u = sub(idx[1], a), v = sub(idx[2], a), w = sub(idx[3], a);
        V vw = cross(v, w), wu = cross(w, u), uv = cross(u, v);
        i128 uu = dot(u, u), vv = dot(v, v), ww = dot(w, w);
        V t = {uu * vw.x + vv * wu.x + ww * uv.x, uu * vw.y + vv * wu.y + ww * uv.y, uu * vw.z + vv * wu.z + ww * uv.z};
        *X = t;
        *den = 2 * dot(u, vw);
        if (*den < 0) { X->x = -X->x; X->y = -X->y; X->z = -X->z; *den = -*den; }
    }
    return *den != 0;
}
int main(void) {
    int k, n;
    if (scanf("%d %d", &k, &n) != 2) return 1;
    for (int i = 0; i < n; i++)
        if (scanf("%lld %lld %lld", &P[i][0], &P[i][1], &P[i][2]) != 3) return 1;
    int N = 1 << n, nb = 0;
    Ball* balls = malloc(sizeof(Ball) * N);
    for (int R = 1; R < N; R++) {
        int idx[4], m = 0;
        for (int i = 0; i < n && m <= 4; i++)
            if (R >> i & 1) idx[m++] = i;
        if (m > 4) continue;
        V X;
        i128 den;
        if (!ball(idx, m, &X, &den)) continue;
        int C = 0;
        for (int q = 0; q < n; q++) {
            V d = sub(q, idx[0]);
            if (den * dot(d, d) - 2 * dot(d, X) <= 0) C |= 1 << q;
        }
        double dd = (double)den, rx = (double)X.x / dd, ry = (double)X.y / dd, rz = (double)X.z / dd;
        Ball b = {R, C, sqrt(rx * rx + ry * ry + rz * rz)};
        balls[nb++] = b;
    }
    qsort(balls, nb, sizeof(Ball), cmp);
    double* r = malloc(sizeof(double) * N);
    r[0] = 0;
    for (int S = 1; S < N; S++) {
        r[S] = -1;
        for (int b = 0; b < nb; b++)
            if ((balls[b].R & S) == balls[b].R && (balls[b].C & S) == S) { r[S] = balls[b].r; break; }
        if (r[S] < 0) { fprintf(stderr, "no ball for subset %d\n", S); return 1; }
    }
    double* prev = r;
    printf("%.12f ", r[N - 1]);
    for (int j = 2; j <= k; j++) {
        double* o = malloc(sizeof(double) * N);
        for (int S = 0; S < N; S++) {
            double best = prev[S];
            if (S) {
                int low = S & -S, rest = S ^ low;
                for (int U = rest;; U = (U - 1) & rest) {
                    int T = U | low;
                    if (T != S) {
                        double v = r[T] + prev[S ^ T];
                        if (v < best - 1e-12) best = v;
                    }
                    if (U == 0) break;
                }
            }
            o[S] = best;
        }
        printf("%.12f ", o[N - 1]);
        prev = o;
    }
    printf("\n");
    return 0;
}
