// The core of the evaluator. For one set of coordinates, it returns the score of overlap of each spanning tree and the margin of the embedding in 3 dimensions.
// The combinatorial structure (faces, edges, BFS order of each spanning tree, wedges, shared points) is precomputed in Python (python/fasteval.py) and passed in.
// Python calls evaluate with ctypes (python/ceval.py).
#include <cmath>
#include <cstddef>

#include "embedding.hpp"
#include "geometry.hpp"

using namespace ufc;

namespace {

// Work arrays, reused by every call (the search calls it from one thread per process, so sharing them is safe)
double Q[MAXF][2 * MAXK];
double H[MAXF][MAXF][6];
double TLc[MAXT][6];
double wgap[1 << 20];
Vec3 T3[MAXT][3];
int G3[MAXT][3];

}  // namespace

extern "C" int evaluate(int n, int m, int ne, const double* Vin,
                        const int* fptr, const int* fidx,
                        const int* edge_uv, const int* edge_f,
                        int T, const int* order, const int* par,
                        int ntri, const int* tri_face,
                        int npair, const int* pI, const int* pJ,
                        const unsigned char* share,
                        int nw, const int* w_tree, const int* w_ptr, const int* w_corner,
                        double tol, int do_embed,
                        double* score, double* embed, double* curv, double* maxdep_out) {
    Vec3 V[MAXV];
    for (int i = 0; i < n; i++) V[i] = {Vin[3 * i], Vin[3 * i + 1], Vin[3 * i + 2]};

    // orientation: if the signed volume is negative, mirror (a mirror image of an edge unfolding is a mirror image; the overlap does not change)
    double vol = 0;
    for (int f = 0; f < m; f++) {
        int k = fptr[f + 1] - fptr[f];
        const int* fv = fidx + fptr[f];
        for (int j = 1; j < k - 1; j++) vol += dot(V[fv[0]], cross(V[fv[j]], V[fv[j + 1]]));
    }
    if (vol < 0)
        for (int i = 0; i < n; i++) V[i].x = -V[i].x;

    // local coordinates of the faces, angles, triangulation
    double corner[MAXF * MAXK];
    int tri[MAXF][3 * MAXK];
    Vec3 nrml[MAXF];
    int ncorner = 0;
    double mg_face = 1e300;
    for (int f = 0; f < m; f++) {
        int k = fptr[f + 1] - fptr[f];
        const int* fv = fidx + fptr[f];
        Vec3 P[MAXK];
        for (int j = 0; j < k; j++) P[j] = V[fv[j]];
        Vec3 nn = newell_normal(P, k);
        nrml[f] = nn;
        Vec3 e1 = P[1] - P[0];
        e1 = e1 * (1.0 / norm(e1));
        Vec3 e2 = cross(nn, e1);
        for (int j = 0; j < k; j++) {
            Vec3 d = P[j] - P[0];
            Q[f][2 * j] = dot(d, e1);
            Q[f][2 * j + 1] = dot(d, e2);
        }
        for (int j = 0; j < k; j++) corner[ncorner++] = interior_angle(Q[f], k, j);
        if (do_embed) {
            double mf = face_simple_margin(Q[f], k);
            if (mf < mg_face) mg_face = mf;
            // planarity (the distance from the plane of the face)
            for (int j = 0; j < k; j++) {
                double h = std::fabs(dot(P[j] - P[0], nn));
                if (h > 1e-9 * (1 + norm(P[j] - P[0]))) mg_face = -1;
            }
        }
        if (mg_face < 0 && do_embed) {
            *embed = -1;
            return 1;
        }
        if (k == 3) {
            tri[f][0] = 0;
            tri[f][1] = 1;
            tri[f][2] = 2;
        } else if (!triangulate(Q[f], k, tri[f])) {
            *embed = -1;
            return 2;
        }
    }
    double faceL = 0;
    for (int e = 0; e < ne; e++) faceL += norm(V[edge_uv[2 * e]] - V[edge_uv[2 * e + 1]]);
    double L = faceL / ne;

    // curvature
    {
        int c = 0;
        for (int i = 0; i < n; i++) curv[i] = TWO_PI;
        for (int f = 0; f < m; f++)
            for (int j = fptr[f]; j < fptr[f + 1]; j++) curv[fidx[j]] -= corner[c++];
    }

    // the hinge maps H[f][g]: from the local coordinates of g to those of f when unfolded along their edge (rotation and translation)
    for (int e = 0; e < ne; e++) {
        int u = edge_uv[2 * e], v = edge_uv[2 * e + 1];
        for (int s = 0; s < 2; s++) {
            int f = edge_f[2 * e + s], g = edge_f[2 * e + 1 - s];
            int ku = -1, kv = -1, gu = -1, gv = -1;
            for (int j = fptr[f]; j < fptr[f + 1]; j++) {
                if (fidx[j] == u) ku = j - fptr[f];
                if (fidx[j] == v) kv = j - fptr[f];
            }
            for (int j = fptr[g]; j < fptr[g + 1]; j++) {
                if (fidx[j] == u) gu = j - fptr[g];
                if (fidx[j] == v) gv = j - fptr[g];
            }
            const double* Pu = Q[f] + 2 * ku;
            const double* Pv = Q[f] + 2 * kv;
            const double* qu = Q[g] + 2 * gu;
            const double* qv = Q[g] + 2 * gv;
            double th = std::atan2(Pv[1] - Pu[1], Pv[0] - Pu[0]) - std::atan2(qv[1] - qu[1], qv[0] - qu[0]);
            double c = std::cos(th), sn = std::sin(th);
            double* Hm = H[f][g];
            Hm[0] = c;
            Hm[1] = -sn;
            Hm[2] = Pu[0] - (c * qu[0] - sn * qu[1]);
            Hm[3] = sn;
            Hm[4] = c;
            Hm[5] = Pu[1] - (sn * qu[0] + c * qu[1]);
        }
    }

    // the local coordinates of the triangles (in the order of the slots)
    {
        int s = 0;
        for (int f = 0; f < m; f++) {
            int k = fptr[f + 1] - fptr[f];
            for (int t = 0; t < k - 2; t++, s++)
                for (int j = 0; j < 3; j++) {
                    int lk = tri[f][3 * t + j];
                    TLc[s][2 * j] = Q[f][2 * lk];
                    TLc[s][2 * j + 1] = Q[f][2 * lk + 1];
                }
        }
    }

    // the angular gaps of the wedges (the runs of faces around a vertex separated by cut edges); the least for each tree
    for (int t = 0; t < T; t++) wgap[t] = 1e300;
    for (int w = 0; w < nw; w++) {
        double s = 0;
        for (int j = w_ptr[w]; j < w_ptr[w + 1]; j++) s += corner[w_corner[j]];
        double g = TWO_PI - s;
        if (g < wgap[w_tree[w]]) wgap[w_tree[w]] = g;
    }

    // unfold each tree, and measure the overlap of each pair of triangles
    for (int t = 0; t < T; t++) {
        double M[MAXF][6];
        int root = order[t * m];
        M[root][0] = 1;
        M[root][1] = 0;
        M[root][2] = 0;
        M[root][3] = 0;
        M[root][4] = 1;
        M[root][5] = 0;
        for (int s = 1; s < m; s++) {
            int g = order[t * m + s], f = par[t * m + s];
            const double* A = M[f];
            const double* B = H[f][g];
            double* C = M[g];
            C[0] = A[0] * B[0] + A[1] * B[3];
            C[1] = A[0] * B[1] + A[1] * B[4];
            C[2] = A[0] * B[2] + A[1] * B[5] + A[2];
            C[3] = A[3] * B[0] + A[4] * B[3];
            C[4] = A[3] * B[1] + A[4] * B[4];
            C[5] = A[3] * B[2] + A[4] * B[5] + A[5];
        }
        double Pt[MAXT][6];
        for (int s = 0; s < ntri; s++) {
            const double* Mf = M[tri_face[s]];
            for (int j = 0; j < 3; j++) {
                double x = TLc[s][2 * j], y = TLc[s][2 * j + 1];
                Pt[s][2 * j] = Mf[0] * x + Mf[1] * y + Mf[2];
                Pt[s][2 * j + 1] = Mf[3] * x + Mf[4] * y + Mf[5];
            }
        }
        double maxdep = -1e300, sep = 1e300;
        const unsigned char* sh = share + static_cast<std::size_t>(t) * npair;
        for (int p = 0; p < npair; p++) {
            double d = sat_depth(Pt[pI[p]], Pt[pJ[p]]) / L;
            if (d > maxdep) maxdep = d;
            if (!sh[p] && -d < sep) sep = -d;
        }
        // the depth if they overlap (positive); otherwise minus the margin to an overlap
        double clear = wgap[t] < sep ? wgap[t] : sep;
        score[t] = maxdep > tol ? maxdep : -clear;
        if (maxdep_out) maxdep_out[t] = maxdep;
    }

    if (!do_embed) {
        *embed = 0;
        return 0;
    }

    // the margin of the embedding in 3 dimensions (the least of the distances divided by the average edge length and of the distances of the dihedral angles from 0, pi and 2 pi)
    double mg = mg_face;
    int tf[MAXT];
    {
        int s = 0;
        for (int f = 0; f < m; f++) {
            int k = fptr[f + 1] - fptr[f];
            for (int t = 0; t < k - 2; t++, s++) {
                tf[s] = f;
                for (int j = 0; j < 3; j++) {
                    int gv = fidx[fptr[f] + tri[f][3 * t + j]];
                    G3[s][j] = gv;
                    T3[s][j] = V[gv];
                }
            }
        }
    }
    for (int a = 0; a < ntri; a++)
        for (int b = a + 1; b < ntri; b++) {
            if (tf[a] == tf[b]) continue;
            int ns = 0, sv = -1;
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                    if (G3[a][i] == G3[b][j]) {
                        ns++;
                        sv = G3[a][i];
                    }
            if (ns == 0) {
                double d = triangle_triangle_dist(T3[a], T3[b]) / L;
                if (d == 0) {
                    *embed = -1;
                    return 0;
                }
                if (d < mg) mg = d;
            } else if (ns == 1) {
                Vec3 oa[2], ob[2];
                int ia = 0, ib = 0;
                for (int i = 0; i < 3; i++) {
                    if (G3[a][i] != sv) oa[ia++] = T3[a][i];
                    if (G3[b][i] != sv) ob[ib++] = T3[b][i];
                }
                double d1 = segment_triangle_dist(oa[0], oa[1], T3[b]);
                double d2 = segment_triangle_dist(ob[0], ob[1], T3[a]);
                double d = d1 < d2 ? d1 : d2;
                if (d == 0 || cones_overlap(V[sv], oa[0], oa[1], ob[0], ob[1])) {
                    *embed = -1;
                    return 0;
                }
                if (d / L < mg) mg = d / L;
            }
        }
    // dihedral angles (avoid neighbouring faces folding onto each other or lying in one plane)
    for (int e = 0; e < ne; e++) {
        int u = edge_uv[2 * e], v = edge_uv[2 * e + 1];
        int f = edge_f[2 * e], g = edge_f[2 * e + 1];
        Vec3 ed = V[v] - V[u];
        ed = ed * (1.0 / norm(ed));
        Vec3 wf = cross(nrml[f], ed), wg = cross(ed, nrml[g]);
        double phi = std::atan2(dot(cross(wf, wg), ed), dot(wf, wg));
        double dh = std::fmod(-phi + 2 * TWO_PI, TWO_PI);
        double c = dh;
        if (TWO_PI - dh < c) c = TWO_PI - dh;
        if (std::fabs(dh - PI) < c) c = std::fabs(dh - PI);
        if (c < mg) mg = c;
    }
    *embed = mg;
    return 0;
}
