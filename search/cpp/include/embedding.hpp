// Parts of the test of the embedding in 3 dimensions: segment-triangle intersection, distances, and the overlap of two triangles that share a vertex.
#pragma once

#include <cmath>

#include "geometry.hpp"

namespace ufc {

// Whether the segment pq meets the closed triangle abc (the coplanar case counts as not meeting; general position assumed)
inline bool segment_hits_triangle(Vec3 p, Vec3 q, Vec3 a, Vec3 b, Vec3 c) {
    Vec3 n = cross(b - a, c - a);
    double dp = dot(p - a, n), dq = dot(q - a, n);
    if (dp * dq > 0) return false;
    if (std::fabs(dp - dq) < 1e-14) return false;
    double t = dp / (dp - dq);
    Vec3 x = p + (q - p) * t;
    double c1 = dot(cross(b - a, x - a), n);
    double c2 = dot(cross(c - b, x - b), n);
    double c3 = dot(cross(a - c, x - c), n);
    return (c1 >= 0 && c2 >= 0 && c3 >= 0) || (c1 <= 0 && c2 <= 0 && c3 <= 0);
}

inline double segment_segment_dist(Vec3 p1, Vec3 q1, Vec3 p2, Vec3 q2) {
    Vec3 d1 = q1 - p1, d2 = q2 - p2, r = p1 - p2;
    double a = dot(d1, d1), e = dot(d2, d2), f = dot(d2, r);
    if (a < 1e-30 && e < 1e-30) return norm(r);
    if (a < 1e-30) {
        double t = clamp01(f / e);
        return norm(p1 - (p2 + d2 * t));
    }
    double c = dot(d1, r);
    if (e < 1e-30) {
        double s = clamp01(-c / a);
        return norm((p1 + d1 * s) - p2);
    }
    double b = dot(d1, d2), den = a * e - b * b;
    double s = den > 1e-18 ? clamp01((b * f - c * e) / den) : 0.0;
    double t = (b * s + f) / e;
    if (t < 0) {
        t = 0;
        s = clamp01(-c / a);
    } else if (t > 1) {
        t = 1;
        s = clamp01((b - c) / a);
    }
    return norm((p1 + d1 * s) - (p2 + d2 * t));
}

inline double point_triangle_dist(Vec3 p, Vec3 a, Vec3 b, Vec3 c) {
    Vec3 n = cross(b - a, c - a);
    n = n * (1.0 / norm(n));
    double h = dot(p - a, n);
    Vec3 x = p - n * h;
    double c1 = dot(cross(b - a, x - a), n);
    double c2 = dot(cross(c - b, x - b), n);
    double c3 = dot(cross(a - c, x - c), n);
    if (c1 >= 0 && c2 >= 0 && c3 >= 0) return std::fabs(h);
    double d = segment_segment_dist(p, p, a, b), d2 = segment_segment_dist(p, p, b, c);
    if (d2 < d) d = d2;
    d2 = segment_segment_dist(p, p, c, a);
    return d2 < d ? d2 : d;
}

inline double segment_triangle_dist(Vec3 p, Vec3 q, const Vec3* T) {
    if (segment_hits_triangle(p, q, T[0], T[1], T[2])) return 0;
    double d = point_triangle_dist(p, T[0], T[1], T[2]), d2 = point_triangle_dist(q, T[0], T[1], T[2]);
    if (d2 < d) d = d2;
    for (int i = 0; i < 3; i++) {
        d2 = segment_segment_dist(p, q, T[i], T[(i + 1) % 3]);
        if (d2 < d) d = d2;
    }
    return d;
}

// The distance between two triangles with no shared vertex (0 if they meet)
inline double triangle_triangle_dist(const Vec3* A, const Vec3* B) {
    for (int i = 0; i < 3; i++) {
        if (segment_hits_triangle(A[i], A[(i + 1) % 3], B[0], B[1], B[2])) return 0;
        if (segment_hits_triangle(B[i], B[(i + 1) % 3], A[0], A[1], A[2])) return 0;
    }
    double d = 1e300, d2;
    for (int i = 0; i < 3; i++) {
        d2 = point_triangle_dist(A[i], B[0], B[1], B[2]);
        if (d2 < d) d = d2;
        d2 = point_triangle_dist(B[i], A[0], A[1], A[2]);
        if (d2 < d) d = d2;
        for (int j = 0; j < 3; j++) {
            d2 = segment_segment_dist(A[i], A[(i + 1) % 3], B[j], B[(j + 1) % 3]);
            if (d2 < d) d = d2;
        }
    }
    return d;
}

// Whether the direction d lies in the cone spanned by x1 and x2 (in the plane with normal n)
inline bool in_cone(Vec3 x1, Vec3 x2, Vec3 n, Vec3 d) {
    return dot(cross(x1, d), n) >= 0 && dot(cross(d, x2), n) >= 0;
}

// Whether the triangles (v, a1, a2) and (v, b1, b2) that share the vertex v also meet beyond v.
// Their intersection is a segment on the line where the two planes meet, so it suffices to check whether one direction of that line lies in both cones
inline bool cones_overlap(Vec3 v, Vec3 a1, Vec3 a2, Vec3 b1, Vec3 b2) {
    Vec3 n1 = cross(a1 - v, a2 - v), n2 = cross(b1 - v, b2 - v);
    Vec3 u = cross(n1, n2);
    double nu = norm(u);
    if (nu < 1e-14 * norm(n1) * norm(n2)) return true;   // coplanar: dangerous, so taken as an overlap
    u = u * (1.0 / nu);
    for (int s = 0; s < 2; s++) {
        Vec3 d = s ? u * -1.0 : u;
        if (in_cone(a1 - v, a2 - v, n1, d) && in_cone(b1 - v, b2 - v, n2, d)) return true;
    }
    return false;
}

}  // namespace ufc
