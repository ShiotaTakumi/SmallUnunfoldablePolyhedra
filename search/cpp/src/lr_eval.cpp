// Measure the overlap of edge unfoldings for the LR trees only (the spanning trees all of whose leaves are tips; listed by cpp/src/lr_count.cpp).
// All faces are triangles. The overlap is measured as in cpp/src/evaluator.cpp:
//   for each tree, the faces are laid out in the plane from face 0 along the uncut edges, and for each pair of faces the depth of penetration by the separating axes (divided by the average edge length) is measured.
//   Around a vertex, the excess over 2 pi of the angle sum of a run of faces separated by cut edges (a wedge) also counts as an overlap.
//   Score = the greatest depth if it exceeds tol (positive); otherwise -min(the least angular gap of the wedges, the least width of separation of the pairs that share no vertex).
//   A tree with score at most tol is counted as without overlap.
//   With stop > 0, a tree stops at the first pair deeper than stop and returns that depth (the true score is at least that).
//   The objective of the search, sum max(0, margin - score), does not change if stop >= margin.
// evaluator.cpp receives the combinatorial structure (the order of the faces, the wedges) precomputed in Python for every spanning tree; here it is made for each tree on the fly
// (so that it can be used for numbers of vertices whose spanning trees cannot all be listed). The test of the embedding in 3 dimensions is not included (the test of evaluator.cpp is called separately).
// Python calls it with ctypes (python/acute/lr_eval.py).
#include <algorithm>
#include <cmath>
#include <thread>
#include <utility>
#include <vector>

#include "geometry.hpp"

using namespace ufc;

namespace {

constexpr int NV = 40;    // the largest number of vertices
constexpr int NF = 72;    // the largest number of faces
constexpr int NE = 108;   // the largest number of edges
constexpr int ND = 40;    // the largest degree of a vertex

// what depends only on the coordinates and the type (not on the tree)
struct Shape {
    int n, m, ne;
    double L;                     // the average edge length
    double Q[NF][6];              // the local coordinates of the faces (3 points x 2)
    double ang[NF][3];            // the angles of the faces
    double H[NF][3][6];           // H[f][k]: from the local coordinates of the face beyond the k-th edge of f to those of f (rotation and translation)
    int fnb[NF][3], fed[NF][3];   // the face beyond the k-th edge (f[k], f[k+1]) of face f, and the number of that edge
    int deg[NV];                  // the number of faces around each vertex
    int arF[NV][ND], arE[NV][ND]; // the cyclic sequence of the faces around a vertex, and the edge between arF[j] and arF[j+1]
    double arA[NV][ND];           // the angle of that face at this vertex
    int npair;                    // the number of pairs of faces
    unsigned char pa[NF * NF / 2], pb[NF * NF / 2];   // the order in which pairs of faces are checked (the pairs that most often ended a tree first)
};

// for each pair of faces, how often it ended a tree (halved before each call, then added to); used only to order the checks, it does not change the results
long long g_hits[NF][NF];

// The score of one tree. With count_only, 1.0 as soon as an overlap is known (0.0 if none)
double tree_score(const Shape& S, const unsigned char* tree, double tol, bool count_only, double stop, int* hits) {
    bool cut[NE] = {false};
    for (int i = 0; i < S.n - 1; i++) cut[tree[i]] = true;
    const int m = S.m;

    // the angular gaps of the wedges, and the pairs of faces in one wedge (they spread out from a shared vertex, so they are left out of the widths of separation)
    static thread_local bool share[NF][NF];
    if (!count_only)
        for (int a = 0; a < m; a++)
            for (int b = 0; b < m; b++) share[a][b] = false;
    double wgap = 1e300;
    for (int v = 0; v < S.n; v++) {
        int k = S.deg[v], first = -1;
        for (int j = 0; j < k; j++)
            if (cut[S.arE[v][j]]) { first = j; break; }
        if (first < 0) return count_only ? 1.0 : 1e300;   // a spanning tree cuts an edge at every vertex (should not happen)
        int j = first;
        do {
            // the faces from the one after j up to the one before the next cut edge form one wedge
            int grp[ND], len = 0;
            double s = 0;
            int t = j;
            do {
                t = (t + 1) % k;
                grp[len++] = S.arF[v][t];
                s += S.arA[v][t];
            } while (!cut[S.arE[v][t]]);
            if (len >= 2) {
                double g = TWO_PI - s;
                if (g < wgap) wgap = g;
                if (!count_only)
                    for (int a = 0; a < len; a++)
                        for (int b = a + 1; b < len; b++) share[grp[a]][grp[b]] = share[grp[b]][grp[a]] = true;
            }
            j = t;
        } while (j != first);
    }
    if (count_only && wgap < -tol) return 1.0;

    // lay out the faces from face 0 along the uncut edges
    double M[NF][6], Pt[NF][6];
    bool seen[NF] = {false};
    int q[NF], qh = 0, qt = 0;
    M[0][0] = 1; M[0][1] = 0; M[0][2] = 0; M[0][3] = 0; M[0][4] = 1; M[0][5] = 0;
    seen[0] = true;
    q[qt++] = 0;
    while (qh < qt) {
        int f = q[qh++];
        const double* A = M[f];
        for (int j = 0; j < 3; j++) {
            double x = S.Q[f][2 * j], y = S.Q[f][2 * j + 1];
            Pt[f][2 * j] = A[0] * x + A[1] * y + A[2];
            Pt[f][2 * j + 1] = A[3] * x + A[4] * y + A[5];
        }
        for (int kk = 0; kk < 3; kk++) {
            int g = S.fnb[f][kk];
            if (cut[S.fed[f][kk]] || seen[g]) continue;
            const double* B = S.H[f][kk];
            double* C = M[g];
            C[0] = A[0] * B[0] + A[1] * B[3];
            C[1] = A[0] * B[1] + A[1] * B[4];
            C[2] = A[0] * B[2] + A[1] * B[5] + A[2];
            C[3] = A[3] * B[0] + A[4] * B[3];
            C[4] = A[3] * B[1] + A[4] * B[4];
            C[5] = A[3] * B[2] + A[4] * B[5] + A[5];
            seen[g] = true;
            q[qt++] = g;
        }
    }
    if (qt != m) return count_only ? 1.0 : 1e300;         // if it is not a spanning tree the faces are not connected (should not happen)

    double maxdep = -1e300, sep = 1e300;
    for (int p = 0; p < S.npair; p++) {
        int a = S.pa[p], b = S.pb[p];
        double d = sat_depth(Pt[a], Pt[b]) / S.L;
        if (count_only) {
            if (d > tol) { hits[p]++; return 1.0; }
            continue;
        }
        if (stop > 0 && d > stop) { hits[p]++; return d; }
        if (d > maxdep) maxdep = d;
        if (!share[a][b] && -d < sep) sep = -d;
    }
    if (count_only) return 0.0;
    double clear = wgap < sep ? wgap : sep;
    return maxdep > tol ? maxdep : -clear;
}

}  // namespace

// F: the faces (3m numbers, oriented so that neighbouring faces traverse their shared edge in opposite directions). edge_uv: the edges (2ne numbers).
// trees: n-1 edge numbers (into edge_uv) for each tree. If score is nullptr, only the number (fast).
// Returns the number of trees without overlap (score at most tol), or -1 if the input is wrong.
extern "C" long long lr_evaluate(int n, int m, const double* Vin, const int* F, int ne, const int* edge_uv,
                                 long long ntree, const unsigned char* trees, double tol, int nthreads,
                                 double stop, double* score) {
    if (n > NV || m > NF || ne > NE || n < 4) return -1;
    static thread_local Shape S;
    S.n = n; S.m = m; S.ne = ne;
    Vec3 V[NV];
    for (int i = 0; i < n; i++) V[i] = {Vin[3 * i], Vin[3 * i + 1], Vin[3 * i + 2]};
    // orientation: if the signed volume is negative, mirror (a mirror image of an edge unfolding is a mirror image; the overlap does not change)
    double vol = 0;
    for (int f = 0; f < m; f++) vol += dot(V[F[3 * f]], cross(V[F[3 * f + 1]], V[F[3 * f + 2]]));
    if (vol < 0)
        for (int i = 0; i < n; i++) V[i].x = -V[i].x;

    static thread_local int eid[NV][NV];
    for (int a = 0; a < n; a++)
        for (int b = 0; b < n; b++) eid[a][b] = -1;
    double sumL = 0;
    for (int e = 0; e < ne; e++) {
        int u = edge_uv[2 * e], v = edge_uv[2 * e + 1];
        eid[u][v] = eid[v][u] = e;
        sumL += norm(V[u] - V[v]);
    }
    S.L = sumL / ne;

    // local coordinates and angles of the faces
    for (int f = 0; f < m; f++) {
        Vec3 P[3] = {V[F[3 * f]], V[F[3 * f + 1]], V[F[3 * f + 2]]};
        Vec3 nn = newell_normal(P, 3);
        Vec3 e1 = P[1] - P[0];
        e1 = e1 * (1.0 / norm(e1));
        Vec3 e2 = cross(nn, e1);
        for (int j = 0; j < 3; j++) {
            Vec3 d = P[j] - P[0];
            S.Q[f][2 * j] = dot(d, e1);
            S.Q[f][2 * j + 1] = dot(d, e2);
        }
        for (int j = 0; j < 3; j++) S.ang[f][j] = interior_angle(S.Q[f], 3, j);
    }
    // the face beyond an edge (with consistent orientation, beyond the face with the edge u->v is the face with v->u)
    static thread_local int dface[NV][NV];
    for (int a = 0; a < n; a++)
        for (int b = 0; b < n; b++) dface[a][b] = -1;
    for (int f = 0; f < m; f++)
        for (int k = 0; k < 3; k++) {
            int u = F[3 * f + k], v = F[3 * f + (k + 1) % 3];
            if (dface[u][v] != -1 || eid[u][v] < 0) return -1;
            dface[u][v] = f;
        }
    for (int f = 0; f < m; f++)
        for (int k = 0; k < 3; k++) {
            int u = F[3 * f + k], v = F[3 * f + (k + 1) % 3];
            int g = dface[v][u];
            if (g < 0) return -1;
            S.fnb[f][k] = g;
            S.fed[f][k] = eid[u][v];
            int gu = -1, gv = -1;
            for (int j = 0; j < 3; j++) {
                if (F[3 * g + j] == u) gu = j;
                if (F[3 * g + j] == v) gv = j;
            }
            const double* Pu = S.Q[f] + 2 * k;
            const double* Pv = S.Q[f] + 2 * ((k + 1) % 3);
            const double* qu = S.Q[g] + 2 * gu;
            const double* qv = S.Q[g] + 2 * gv;
            double th = std::atan2(Pv[1] - Pu[1], Pv[0] - Pu[0]) - std::atan2(qv[1] - qu[1], qv[0] - qu[0]);
            double c = std::cos(th), sn = std::sin(th);
            double* Hm = S.H[f][k];
            Hm[0] = c; Hm[1] = -sn; Hm[2] = Pu[0] - (c * qu[0] - sn * qu[1]);
            Hm[3] = sn; Hm[4] = c; Hm[5] = Pu[1] - (sn * qu[0] + c * qu[1]);
        }
    // the cyclic sequence of the faces around each vertex
    for (int v = 0; v < n; v++) {
        int f0 = -1;
        for (int f = 0; f < m && f0 < 0; f++)
            for (int k = 0; k < 3; k++)
                if (F[3 * f + k] == v) f0 = f;
        if (f0 < 0) return -1;
        int f = f0, d = 0;
        do {
            if (d >= ND) return -1;
            int k = 0;
            while (F[3 * f + k] != v) k++;
            S.arF[v][d] = f;
            S.arE[v][d] = S.fed[f][k];          // the edge (v, next vertex); beyond it is the next face of the sequence
            S.arA[v][d] = S.ang[f][k];
            d++;
            f = S.fnb[f][k];
        } while (f != f0);
        S.deg[v] = d;
    }

    // the order in which pairs of faces are checked: the pairs that ended trees most often in earlier calls first
    {
        std::vector<std::pair<long long, int>> ord;
        for (int a = 0; a < m; a++)
            for (int b = a + 1; b < m; b++) ord.push_back({-g_hits[a][b], a * NF + b});
        std::sort(ord.begin(), ord.end());
        S.npair = static_cast<int>(ord.size());
        for (int p = 0; p < S.npair; p++) {
            S.pa[p] = static_cast<unsigned char>(ord[p].second / NF);
            S.pb[p] = static_cast<unsigned char>(ord[p].second % NF);
        }
    }
    const bool count_only = score == nullptr;
    const int stride = n - 1;
    if (nthreads < 1) nthreads = 1;
    if (nthreads > ntree) nthreads = ntree > 0 ? static_cast<int>(ntree) : 1;
    std::vector<long long> non(nthreads, 0);
    std::vector<std::vector<int>> hits(nthreads, std::vector<int>(S.npair, 0));
    const Shape* Sp = &S;
    auto work = [&, Sp](int w) {
        long long lo = ntree * w / nthreads, hi = ntree * (w + 1) / nthreads, c = 0;
        for (long long t = lo; t < hi; t++) {
            double s = tree_score(*Sp, trees + t * stride, tol, count_only, stop, hits[w].data());
            if (count_only) c += s == 0.0;
            else { score[t] = s; c += s <= tol; }
        }
        non[w] = c;
    };
    if (nthreads == 1) work(0);
    else {
        std::vector<std::thread> th;
        for (int w = 0; w < nthreads; w++) th.emplace_back(work, w);
        for (auto& t : th) t.join();
    }
    for (int p = 0; p < S.npair; p++) {
        long long h = 0;
        for (int w = 0; w < nthreads; w++) h += hits[w][p];
        long long& g = g_hits[S.pa[p]][S.pb[p]];
        g = g / 2 + h;
    }
    long long total = 0;
    for (long long c : non) total += c;
    return total;
}
