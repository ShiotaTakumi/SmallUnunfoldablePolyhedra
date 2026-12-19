// Geometric parts: vectors in 3 dimensions, polygons in 2 dimensions (interior angles, ear clipping, simplicity), and the depth of overlap of convex triangles.
#pragma once

#include <cmath>

namespace ufc {

#ifndef UFC_MAXV
#define UFC_MAXV 16
#endif
#ifndef UFC_MAXF
#define UFC_MAXF 16
#endif
constexpr int MAXV = UFC_MAXV;      // the largest number of vertices
constexpr int MAXF = UFC_MAXF;      // the largest number of faces
constexpr int MAXK = 12;            // the largest number of vertices of a face
constexpr int MAXT = MAXF * MAXK;   // the largest number of triangles
constexpr double TWO_PI = 6.283185307179586;
constexpr double PI = 3.141592653589793;

struct Vec3 {
    double x = 0, y = 0, z = 0;
};

inline Vec3 operator-(Vec3 a, Vec3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 operator+(Vec3 a, Vec3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 operator*(Vec3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline double dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(Vec3 a, Vec3 b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double norm(Vec3 a) { return std::sqrt(dot(a, a)); }
inline double clamp01(double t) { return t < 0 ? 0 : (t > 1 ? 1 : t); }

// A point in 2 dimensions is a double[2] (pointing into a contiguous array)
inline double cross2(const double* o, const double* a, const double* b) {
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
}

// The interior angle (0..2 pi) at vertex i of a counterclockwise polygon Q with k vertices
inline double interior_angle(const double* Q, int k, int i) {
    const double* p = Q + 2 * i;
    const double* nx = Q + 2 * ((i + 1) % k);
    const double* pv = Q + 2 * ((i + k - 1) % k);
    double ax = nx[0] - p[0], ay = nx[1] - p[1], bx = pv[0] - p[0], by = pv[1] - p[1];
    double a = std::atan2(ax * by - ay * bx, ax * bx + ay * by);
    if (a < 0) a += TWO_PI;
    return a;
}

// Ear clipping. Writes k-2 triples of local numbers into tri. Returns false on failure.
// A non-convex face (such as a non-convex quadrilateral) is split only by diagonals through its interior
inline bool triangulate(const double* Q, int k, int* tri) {
    int idx[MAXK], m = k, nt = 0;
    for (int i = 0; i < k; i++) idx[i] = i;
    int guard = 0;
    while (m > 3 && guard++ < 200) {
        bool found = false;
        for (int t = 0; t < m; t++) {
            int i0 = idx[(t + m - 1) % m], i1 = idx[t], i2 = idx[(t + 1) % m];
            if (cross2(Q + 2 * i0, Q + 2 * i1, Q + 2 * i2) <= 0) continue;
            bool ok = true;
            for (int s = 0; s < m; s++) {
                int j = idx[s];
                if (j == i0 || j == i1 || j == i2) continue;
                const double* p = Q + 2 * j;
                if (cross2(Q + 2 * i0, Q + 2 * i1, p) >= 0 && cross2(Q + 2 * i1, Q + 2 * i2, p) >= 0 &&
                    cross2(Q + 2 * i2, Q + 2 * i0, p) >= 0) {
                    ok = false;
                    break;
                }
            }
            if (ok) {
                tri[3 * nt] = i0;
                tri[3 * nt + 1] = i1;
                tri[3 * nt + 2] = i2;
                nt++;
                for (int s = t; s < m - 1; s++) idx[s] = idx[s + 1];
                m--;
                found = true;
                break;
            }
        }
        if (!found) return false;
    }
    tri[3 * nt] = idx[0];
    tri[3 * nt + 1] = idx[1];
    tri[3 * nt + 2] = idx[2];
    return true;
}

// The depth of penetration of the convex triangles A and B (3 points x 2 coordinates each) by the separating axes.
// Positive: the interiors overlap (by that depth). At most 0: they are apart (minus the width of separation).
// Touching at a shared vertex or edge gives 0, so contact is not taken for overlap
inline double sat_depth(const double* A, const double* B) {
    double best = 1e300;
    for (int w = 0; w < 2; w++) {
        const double* Tm = w ? B : A;
        for (int i = 0; i < 3; i++) {
            const double* p = Tm + 2 * i;
            const double* q = Tm + 2 * ((i + 1) % 3);
            double nx = -(q[1] - p[1]), ny = q[0] - p[0];
            double l = std::sqrt(nx * nx + ny * ny) + 1e-300;
            nx /= l;
            ny /= l;
            double amin = 1e300, amax = -1e300, bmin = 1e300, bmax = -1e300;
            for (int j = 0; j < 3; j++) {
                double a = A[2 * j] * nx + A[2 * j + 1] * ny;
                double b = B[2 * j] * nx + B[2 * j + 1] * ny;
                if (a < amin) amin = a;
                if (a > amax) amax = a;
                if (b < bmin) bmin = b;
                if (b > bmax) bmax = b;
            }
            double ov = (amax < bmax ? amax : bmax) - (amin > bmin ? amin : bmin);
            if (ov < best) best = ov;
        }
    }
    return best;
}

inline bool segments_cross2(const double* p1, const double* q1, const double* p2, const double* q2) {
    double d1 = cross2(p2, q2, p1), d2 = cross2(p2, q2, q1);
    double d3 = cross2(p1, q1, p2), d4 = cross2(p1, q1, q2);
    return d1 * d2 < 0 && d3 * d4 < 0;
}

inline double point_segment_dist2(const double* p, const double* a, const double* b) {
    double abx = b[0] - a[0], aby = b[1] - a[1];
    double t = clamp01(((p[0] - a[0]) * abx + (p[1] - a[1]) * aby) / (abx * abx + aby * aby));
    double dx = p[0] - a[0] - t * abx, dy = p[1] - a[1] - t * aby;
    return std::sqrt(dx * dx + dy * dy);
}

// The margin by which a face (counterclockwise) is a simple polygon:
// the least of the distances between non-adjacent edges (divided by the average edge length) and of the distances of the interior angles from 0, pi and 2 pi.
// -1 if it intersects itself or is reversed
inline double face_simple_margin(const double* Q, int k) {
    double L = 0, area = 0;
    for (int i = 0; i < k; i++) {
        const double* p = Q + 2 * i;
        const double* q = Q + 2 * ((i + 1) % k);
        L += std::hypot(q[0] - p[0], q[1] - p[1]);
        area += p[0] * q[1] - q[0] * p[1];
    }
    L /= k;
    if (area <= 0) return -1;
    double mg = 1e300;
    for (int i = 0; i < k; i++)
        for (int j = i + 1; j < k; j++) {
            if (j == i + 1 || (i == 0 && j == k - 1)) continue;
            const double* p1 = Q + 2 * i;
            const double* q1 = Q + 2 * ((i + 1) % k);
            const double* p2 = Q + 2 * j;
            const double* q2 = Q + 2 * ((j + 1) % k);
            if (segments_cross2(p1, q1, p2, q2)) return -1;
            double d = point_segment_dist2(p1, p2, q2);
            double d2 = point_segment_dist2(q1, p2, q2);
            if (d2 < d) d = d2;
            d2 = point_segment_dist2(p2, p1, q1);
            if (d2 < d) d = d2;
            d2 = point_segment_dist2(q2, p1, q1);
            if (d2 < d) d = d2;
            if (d / L < mg) mg = d / L;
        }
    for (int i = 0; i < k; i++) {
        double a = interior_angle(Q, k, i);
        if (a < mg) mg = a;
        if (TWO_PI - a < mg) mg = TWO_PI - a;
        if (std::fabs(a - PI) < mg) mg = std::fabs(a - PI);
    }
    return mg;
}

// The outward unit normal of a face (Newell's method; the direction is stable for non-convex faces too)
inline Vec3 newell_normal(const Vec3* P, int k) {
    Vec3 n;
    for (int i = 0; i < k; i++) {
        Vec3 a = P[i], b = P[(i + 1) % k];
        n.x += (a.y - b.y) * (a.z + b.z);
        n.y += (a.z - b.z) * (a.x + b.x);
        n.z += (a.x - b.x) * (a.y + b.y);
    }
    return n * (1.0 / norm(n));
}

}  // namespace ufc
