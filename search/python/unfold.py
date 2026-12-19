"""Check whether all edge unfoldings of a small polyhedron overlap.

A polyhedron is given by its vertex coordinates V (n x 3) and its list of faces (cyclic sequences of vertex numbers).
The orientation of the faces is made consistent, counterclockwise seen from outside.

The cut edges of an edge unfolding form a spanning tree (if no vertex has curvature 0 and no subset of the
vertices has curvatures summing to an integer multiple of 2 pi, a forest gives no unfolding; curvature_report checks this).
"""
import numpy as np
from itertools import combinations

TWO_PI = 2.0 * np.pi


# ---------------------------------------------------------------- geometry in 3 dimensions

def newell_normal(P):
    n = np.zeros(3)
    k = len(P)
    for i in range(k):
        a, b = P[i], P[(i + 1) % k]
        n += np.array([(a[1] - b[1]) * (a[2] + b[2]),
                       (a[2] - b[2]) * (a[0] + b[0]),
                       (a[0] - b[0]) * (a[1] + b[1])])
    return n / np.linalg.norm(n)


def orient_faces(faces):
    """Orient the faces so that neighbouring faces traverse their shared edge in opposite directions (the overall sign is not fixed)."""
    faces = [list(f) for f in faces]
    m = len(faces)
    edge_owner = {}
    for i, f in enumerate(faces):
        for k in range(len(f)):
            u, v = f[k], f[(k + 1) % len(f)]
            edge_owner.setdefault(frozenset((u, v)), []).append(i)
    done = [False] * m
    done[0] = True
    stack = [0]
    while stack:
        i = stack.pop()
        f = faces[i]
        directed = {(f[k], f[(k + 1) % len(f)]) for k in range(len(f))}
        for k in range(len(f)):
            u, v = f[k], f[(k + 1) % len(f)]
            for j in edge_owner[frozenset((u, v))]:
                if j == i or done[j]:
                    continue
                g = faces[j]
                gd = {(g[t], g[(t + 1) % len(g)]) for t in range(len(g))}
                if (u, v) in gd:          # same direction: reverse
                    faces[j] = g[::-1]
                done[j] = True
                stack.append(j)
    return faces


def signed_volume(V, faces):
    vol = 0.0
    for f in faces:
        p0 = V[f[0]]
        for k in range(1, len(f) - 1):
            vol += np.dot(p0, np.cross(V[f[k]], V[f[k + 1]]))
    return vol / 6.0


def interior_angles_2d(Q):
    """The interior angles (0..2 pi) of a counterclockwise polygon Q (k x 2)."""
    k = len(Q)
    ang = np.empty(k)
    for i in range(k):
        a = Q[(i + 1) % k] - Q[i]
        b = Q[i - 1] - Q[i]
        ang[i] = np.arctan2(a[0] * b[1] - a[1] * b[0], a @ b) % TWO_PI
    return ang


def triangulate_2d(Q):
    """Triangulation by ear clipping (a list of triples of local numbers). Q is counterclockwise."""
    idx = list(range(len(Q)))
    tris = []

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    guard = 0
    while len(idx) > 3 and guard < 100:
        guard += 1
        m = len(idx)
        for t in range(m):
            i0, i1, i2 = idx[t - 1], idx[t], idx[(t + 1) % m]
            if cross(Q[i0], Q[i1], Q[i2]) <= 0:
                continue
            ok = True
            for j in idx:
                if j in (i0, i1, i2):
                    continue
                p = Q[j]
                if (cross(Q[i0], Q[i1], p) >= 0 and cross(Q[i1], Q[i2], p) >= 0
                        and cross(Q[i2], Q[i0], p) >= 0):
                    ok = False
                    break
            if ok:
                tris.append((i0, i1, i2))
                idx.pop(t)
                break
        else:
            raise ValueError("triangulation failed")
    tris.append(tuple(idx))
    return tris


class Poly:
    def __init__(self, V, faces, names=None):
        self.V = np.asarray(V, dtype=float)
        faces = orient_faces(faces)
        if signed_volume(self.V, faces) < 0:
            faces = [f[::-1] for f in faces]
        self.faces = faces
        self.names = names
        self.n = len(self.V)
        self.m = len(faces)
        self._build()

    # ------------------------------------------------------------ combinatorial structure
    def _build(self):
        V, faces = self.V, self.faces
        self.edges = []
        self.edge_index = {}
        self.edge_faces = []
        for i, f in enumerate(faces):
            for k in range(len(f)):
                u, v = f[k], f[(k + 1) % len(f)]
                key = (min(u, v), max(u, v))
                if key not in self.edge_index:
                    self.edge_index[key] = len(self.edges)
                    self.edges.append(key)
                    self.edge_faces.append([None, None])
                e = self.edge_index[key]
                # slot 0: the face that traverses the edge as u<v, slot 1: the other direction
                self.edge_faces[e][0 if u < v else 1] = i
        self.ne = len(self.edges)
        assert self.n - self.ne + self.m == 2, "Euler characteristic"
        assert all(a is not None and b is not None for a, b in self.edge_faces)

        # local coordinates of the faces
        self.normals = []
        self.Q = []
        for f in faces:
            P = V[f]
            nrm = newell_normal(P)
            e1 = P[1] - P[0]
            e1 /= np.linalg.norm(e1)
            e2 = np.cross(nrm, e1)
            Q = np.stack([(P - P[0]) @ e1, (P - P[0]) @ e2], axis=1)
            self.normals.append(nrm)
            self.Q.append(Q)
        self.angles = [interior_angles_2d(Q) for Q in self.Q]
        self.tris = [triangulate_2d(Q) for Q in self.Q]

        # the cyclic sequences of faces and edges around each vertex
        self.around = []
        for v in range(self.n):
            f0 = next(i for i, f in enumerate(faces) if v in f)
            seq_f, seq_e = [], []
            f = f0
            while True:
                k = faces[f].index(v)
                w = faces[f][(k + 1) % len(faces[f])]
                e = self.edge_index[(min(v, w), max(v, w))]
                seq_f.append(f)
                seq_e.append(e)   # the edge between f and the next face
                a, b = self.edge_faces[e]
                f = b if a == f else a
                if f == f0:
                    break
            self.around.append((seq_f, seq_e))
        self.angle_sum = np.array([
            sum(self.angles[f][faces[f].index(v)] for f in self.around[v][0])
            for v in range(self.n)])
        self.curvature = TWO_PI - self.angle_sum
        self.L = np.mean([np.linalg.norm(V[a] - V[b]) for a, b in self.edges])

    # ------------------------------------------------------------ spanning trees
    def spanning_trees(self):
        if hasattr(self, "_trees"):
            return self._trees
        out = []
        for comb in combinations(range(self.ne), self.n - 1):
            parent = list(range(self.n))

            def find(x):
                while parent[x] != x:
                    parent[x] = parent[parent[x]]
                    x = parent[x]
                return x
            ok = True
            for e in comb:
                a, b = self.edges[e]
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                parent[ra] = rb
            if ok:
                out.append(frozenset(comb))
        self._trees = out
        return out

    def curvature_report(self, tol=1e-9):
        """Whether an unfolding along a forest is possible (curvature 0, or a partial sum that is a multiple of 2 pi)."""
        bad = []
        for v in range(self.n):
            if abs(self.curvature[v]) < tol:
                bad.append(("zero", v))
        for r in range(2, self.n - 1):
            for S in combinations(range(self.n), r):
                s = self.curvature[list(S)].sum() / TWO_PI
                if abs(s - round(s)) < tol:
                    bad.append(("subset", S, s))
        return bad

    # ------------------------------------------------------------ unfolding
    def unfold(self, cut):
        """The unfolding cut along cut (a set of edge numbers): a list of the plane coordinates of each face."""
        uncut = [e for e in range(self.ne) if e not in cut]
        adj = [[] for _ in range(self.m)]
        for e in uncut:
            a, b = self.edge_faces[e]
            adj[a].append((b, e))
            adj[b].append((a, e))
        placed = [None] * self.m
        placed[0] = self.Q[0].copy()
        order = [0]
        parent = {0: None}
        i = 0
        while i < len(order):
            f = order[i]
            i += 1
            for g, e in adj[f]:
                if placed[g] is not None:
                    continue
                u, v = self.edges[e]
                ff, gf = self.faces[f], self.faces[g]
                Pu, Pv = placed[f][ff.index(u)], placed[f][ff.index(v)]
                qu, qv = self.Q[g][gf.index(u)], self.Q[g][gf.index(v)]
                d1, d0 = Pv - Pu, qv - qu
                th = np.arctan2(d1[1], d1[0]) - np.arctan2(d0[1], d0[0])
                c, s = np.cos(th), np.sin(th)
                R = np.array([[c, -s], [s, c]])
                placed[g] = (self.Q[g] - qu) @ R.T + Pu
                parent[g] = (f, e)
                order.append(g)
        assert all(p is not None for p in placed), "uncut edges not a dual tree"
        return placed, parent

    def wedges(self, cut):
        """At each vertex, the groups of faces separated by the cut edges (wedges), and their angle sums."""
        out = []   # (v, [faces], angle_sum)
        for v in range(self.n):
            seq_f, seq_e = self.around[v]
            k = len(seq_f)
            cuts = [t for t in range(k) if seq_e[t] in cut]
            if not cuts:
                out.append((v, list(seq_f), self.angle_sum[v]))
                continue
            for a_i, t in enumerate(cuts):
                t_next = cuts[(a_i + 1) % len(cuts)]
                fs = []
                j = (t + 1) % k
                while True:
                    fs.append(seq_f[j])
                    if j == t_next:
                        break
                    j = (j + 1) % k
                s = sum(self.angles[f][self.faces[f].index(v)] for f in fs)
                out.append((v, fs, s))
        return out


# ---------------------------------------------------------------- overlap in 2 dimensions

def sat_depth(A, B):
    """The depth of penetration of the convex triangles A and B (3x2) by the separating axes.
    Positive: the interiors overlap (the depth). At most 0: they are apart (minus the width of separation)."""
    best = np.inf
    for T in (A, B):
        for i in range(3):
            d = T[(i + 1) % 3] - T[i]
            nrm = np.array([-d[1], d[0]])
            nrm /= np.linalg.norm(nrm)
            pa = A @ nrm
            pb = B @ nrm
            ov = min(pa.max(), pb.max()) - max(pa.min(), pb.min())
            if ov < best:
                best = ov
    return best


def sat_depth_batch(A, B):
    """The vector version of sat_depth. A and B are (N, 3, 2)."""
    out = np.full(A.shape[0], np.inf)
    for T in (A, B):
        for i in range(3):
            d = T[:, (i + 1) % 3] - T[:, i]
            nrm = np.stack([-d[:, 1], d[:, 0]], axis=1)
            nrm /= np.linalg.norm(nrm, axis=1, keepdims=True)
            pa = np.einsum("nkj,nj->nk", A, nrm)
            pb = np.einsum("nkj,nj->nk", B, nrm)
            ov = np.minimum(pa.max(1), pb.max(1)) - np.maximum(pa.min(1), pb.min(1))
            out = np.minimum(out, ov)
    return out


def analyze_tree(P, cut, tol=1e-9):
    """Check one unfolding.
    Returns dict(overlap=bool, depth=the greatest penetration / L, clearance=..., detail=...)"""
    placed, _ = P.unfold(cut)
    L = P.L
    # wedges
    wd = P.wedges(cut)
    share = set()   # the pairs of faces that share a point
    wedge_gap = np.inf
    worst_wedge = None
    for v, fs, s in wd:
        if len(fs) >= 2:
            g = TWO_PI - s
            if g < wedge_gap:
                wedge_gap, worst_wedge = g, (v, fs, s)
        for a, b in combinations(sorted(set(fs)), 2):
            share.add((a, b))
    # pairs of triangles
    pairsA, pairsB, owner = [], [], []
    for f, g in combinations(range(P.m), 2):
        for ta in P.tris[f]:
            for tb in P.tris[g]:
                pairsA.append(placed[f][list(ta)])
                pairsB.append(placed[g][list(tb)])
                owner.append((f, g))
    dep = sat_depth_batch(np.array(pairsA), np.array(pairsB)) / L
    k = int(np.argmax(dep))
    if dep[k] > tol:
        return dict(overlap=True, score=float(dep[k]), pair=owner[k],
                    wedge=worst_wedge)
    # no overlap: how far apart
    sep = np.inf
    sep_pair = None
    for (f, g), d in zip(owner, dep):
        if (f, g) in share:
            continue
        if -d < sep:
            sep, sep_pair = -d, (f, g)
    clearance = min(wedge_gap, sep)
    return dict(overlap=False, score=-float(clearance), wedge_gap=float(wedge_gap),
                sep=float(sep), sep_pair=sep_pair, wedge=worst_wedge)


def analyze(P, tol=1e-9):
    res = []
    for cut in P.spanning_trees():
        r = analyze_tree(P, cut, tol)
        r["cut"] = cut
        res.append(r)
    return res


def edge_names(P, cut):
    nm = P.names or [str(i) for i in range(P.n)]
    return " ".join(nm[a] + nm[b] for a, b in (P.edges[e] for e in sorted(cut)))


# ---------------------------------------------------------------- the embedding in 3 dimensions

def _seg_tri_intersect(p, q, a, b, c, eps=1e-12):
    """Whether the segment pq meets the (closed) triangle abc (general position assumed)."""
    n = np.cross(b - a, c - a)
    dp, dq = (p - a) @ n, (q - a) @ n
    if dp * dq > 0:
        return False
    if abs(dp - dq) < eps:
        return False   # parallel (the coplanar case is handled separately)
    t = dp / (dp - dq)
    x = p + t * (q - p)
    c1 = np.cross(b - a, x - a) @ n
    c2 = np.cross(c - b, x - b) @ n
    c3 = np.cross(a - c, x - c) @ n
    return (c1 >= 0 and c2 >= 0 and c3 >= 0) or (c1 <= 0 and c2 <= 0 and c3 <= 0)


def _seg_seg_dist(p1, q1, p2, q2):
    d1, d2, r = q1 - p1, q2 - p2, p1 - p2
    a, e, f = d1 @ d1, d2 @ d2, d2 @ r
    if a < 1e-30 and e < 1e-30:
        return np.linalg.norm(r)
    if a < 1e-30:
        t = np.clip(f / e, 0, 1)
        return np.linalg.norm(p1 - (p2 + d2 * t))
    if e < 1e-30:
        s = np.clip(-(d1 @ r) / a, 0, 1)
        return np.linalg.norm(p1 + d1 * s - p2)
    c, b = d1 @ r, d1 @ d2
    den = a * e - b * b
    s = np.clip((b * f - c * e) / den, 0, 1) if den > 1e-18 else 0.0
    t = (b * s + f) / e
    if t < 0:
        t, s = 0.0, np.clip(-c / a, 0, 1)
    elif t > 1:
        t, s = 1.0, np.clip((b - c) / a, 0, 1)
    return np.linalg.norm(p1 + d1 * s - (p2 + d2 * t))


def _pt_tri_dist(p, a, b, c):
    n = np.cross(b - a, c - a)
    n /= np.linalg.norm(n)
    x = p - ((p - a) @ n) * n
    c1 = np.cross(b - a, x - a) @ n
    c2 = np.cross(c - b, x - b) @ n
    c3 = np.cross(a - c, x - c) @ n
    if c1 >= 0 and c2 >= 0 and c3 >= 0:
        return abs((p - a) @ n)
    return min(_seg_seg_dist(p, p, a, b), _seg_seg_dist(p, p, b, c),
               _seg_seg_dist(p, p, c, a))


def tri_tri_dist(T1, T2):
    for i in range(3):
        if _seg_tri_intersect(T1[i], T1[(i + 1) % 3], *T2):
            return 0.0
        if _seg_tri_intersect(T2[i], T2[(i + 1) % 3], *T1):
            return 0.0
    d = min(_pt_tri_dist(T1[i], *T2) for i in range(3))
    d = min(d, min(_pt_tri_dist(T2[i], *T1) for i in range(3)))
    for i in range(3):
        for j in range(3):
            d = min(d, _seg_seg_dist(T1[i], T1[(i + 1) % 3], T2[j], T2[(j + 1) % 3]))
    return d


def dihedral_angles(P):
    out = np.empty(P.ne)
    for e, (u, v) in enumerate(P.edges):
        f, g = P.edge_faces[e]          # f runs u->v, g runs v->u
        ed = P.V[v] - P.V[u]
        ed /= np.linalg.norm(ed)
        wf = np.cross(P.normals[f], ed)
        wg = np.cross(ed, P.normals[g])
        phi = np.arctan2(np.cross(wf, wg) @ ed, wf @ wg)
        out[e] = (-phi) % TWO_PI
    return out


def embedding_margin(P):
    """The margin of the embedding (divided by L). Negative means self-intersection.
    Pairs of triangles of the faces are checked by the number of vertices they share."""
    V = P.V
    L = P.L
    tri3 = []   # (face, global idx triple)
    for f, tris in enumerate(P.tris):
        for t in tris:
            tri3.append((f, tuple(P.faces[f][i] for i in t)))
    margin = np.inf
    for (f, t1), (g, t2) in combinations(tri3, 2):
        if f == g:
            continue
        shared = set(t1) & set(t2)
        A, B = V[list(t1)], V[list(t2)]
        if len(shared) == 0:
            d = tri_tri_dist(A, B) / L
            if d == 0:
                return -1.0
            margin = min(margin, d)
        elif len(shared) == 1:
            v = shared.pop()
            a = [x for x in t1 if x != v]
            b = [x for x in t2 if x != v]
            # the opposite edge and the other triangle
            dd = min(_seg_tri_dist(V[a[0]], V[a[1]], B), _seg_tri_dist(V[b[0]], V[b[1]], A))
            if dd == 0 or _cone_overlap(V[v], V[a[0]], V[a[1]], V[b[0]], V[b[1]]):
                return -1.0
            margin = min(margin, dd / L)
    dh = dihedral_angles(P)
    # the dihedral angles may be neither close to 0 or 2 pi nor close to pi
    m2 = min(np.min(dh), np.min(TWO_PI - dh), np.min(np.abs(dh - np.pi)))
    return min(margin, m2)


def _seg_tri_dist(p, q, T):
    if _seg_tri_intersect(p, q, *T):
        return 0.0
    d = min(_pt_tri_dist(p, *T), _pt_tri_dist(q, *T))
    for i in range(3):
        d = min(d, _seg_seg_dist(p, q, T[i], T[(i + 1) % 3]))
    return d


def _cone_overlap(v, a1, a2, b1, b2):
    """Whether the triangles (v,a1,a2) and (v,b1,b2) that share the vertex v meet beyond v."""
    n1 = np.cross(a1 - v, a2 - v)
    n2 = np.cross(b1 - v, b2 - v)
    u = np.cross(n1, n2)
    nu = np.linalg.norm(u)
    if nu < 1e-14 * np.linalg.norm(n1) * np.linalg.norm(n2):
        return True   # coplanar: dangerous, so taken as an overlap
    u /= nu

    def in_cone(x1, x2, n, d):
        # whether d lies in the cone (in the plane) spanned by x1 and x2
        return (np.cross(x1, d) @ n >= 0) and (np.cross(d, x2) @ n >= 0)
    for d in (u, -u):
        if in_cone(a1 - v, a2 - v, n1, d) and in_cone(b1 - v, b2 - v, n2, d):
            return True
    return False
