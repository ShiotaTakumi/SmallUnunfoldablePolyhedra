"""With the combinatorial type fixed, check quickly whether all edge unfoldings overlap while only the coordinates change.

It computes the same quantities as unfold.py (the reference implementation), for all spanning trees at once with numpy.
"""
import numpy as np
from itertools import combinations
from unfold import (Poly, orient_faces, signed_volume, newell_normal,
                    interior_angles_2d, triangulate_2d, TWO_PI, embedding_margin)


class Evaluator:
    def __init__(self, faces, n):
        faces = orient_faces(faces)
        self.faces = faces
        self.n = n
        self.m = len(faces)
        # edges
        self.edges, self.edge_index, self.edge_faces = [], {}, []
        for i, f in enumerate(faces):
            for k in range(len(f)):
                u, v = f[k], f[(k + 1) % len(f)]
                key = (min(u, v), max(u, v))
                if key not in self.edge_index:
                    self.edge_index[key] = len(self.edges)
                    self.edges.append(key)
                    self.edge_faces.append([None, None])
                self.edge_faces[self.edge_index[key]][0 if u < v else 1] = i
        self.ne = len(self.edges)
        # around the vertices
        self.around = []
        for v in range(n):
            f0 = next(i for i, f in enumerate(faces) if v in f)
            seq_f, seq_e = [], []
            f = f0
            while True:
                k = faces[f].index(v)
                w = faces[f][(k + 1) % len(faces[f])]
                e = self.edge_index[(min(v, w), max(v, w))]
                seq_f.append(f)
                seq_e.append(e)
                a, b = self.edge_faces[e]
                f = b if a == f else a
                if f == f0:
                    break
            self.around.append((seq_f, seq_e))
        # numbers of the corners (local number k in face f)
        self.corner_id = {}
        for f, fc in enumerate(faces):
            for k in range(len(fc)):
                self.corner_id[(f, k)] = len(self.corner_id)
        self.ncorner = len(self.corner_id)
        # slots of the triangles
        self.tri_face = []
        for f, fc in enumerate(faces):
            self.tri_face += [f] * (len(fc) - 2)
        self.tri_face = np.array(self.tri_face)
        self.ntri = len(self.tri_face)
        I, J = [], []
        for i in range(self.ntri):
            for j in range(i + 1, self.ntri):
                if self.tri_face[i] != self.tri_face[j]:
                    I.append(i)
                    J.append(j)
        self.pI, self.pJ = np.array(I), np.array(J)
        self.pair_faces = [(self.tri_face[i], self.tri_face[j]) for i, j in zip(I, J)]
        self._trees()

    def _trees(self):
        trees = []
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
                trees.append(frozenset(comb))
        self.trees = trees
        T = len(trees)
        self.T = T
        order = np.zeros((T, self.m), int)
        par = np.zeros((T, self.m), int)
        share = np.zeros((T, len(self.pI)), bool)
        wedge_rows, wedge_tree = [], []
        for t, cut in enumerate(trees):
            adj = [[] for _ in range(self.m)]
            for e in range(self.ne):
                if e in cut:
                    continue
                a, b = self.edge_faces[e]
                adj[a].append(b)
                adj[b].append(a)
            seen = [False] * self.m
            seen[0] = True
            q = [0]
            pr = [0]
            i = 0
            while i < len(q):
                f = q[i]
                i += 1
                for g in adj[f]:
                    if not seen[g]:
                        seen[g] = True
                        q.append(g)
                        pr.append(f)
            assert len(q) == self.m
            order[t], par[t] = q, pr
            # wedges
            sh = set()
            for v in range(self.n):
                seq_f, seq_e = self.around[v]
                k = len(seq_f)
                cuts = [s for s in range(k) if seq_e[s] in cut]
                groups = []
                for a_i, s in enumerate(cuts):
                    s2 = cuts[(a_i + 1) % len(cuts)]
                    fs = []
                    j = (s + 1) % k
                    while True:
                        fs.append(seq_f[j])
                        if j == s2:
                            break
                        j = (j + 1) % k
                    groups.append(fs)
                for fs in groups:
                    if len(fs) >= 2:
                        wedge_rows.append([self.corner_id[(f, self.faces[f].index(v))] for f in fs])
                        wedge_tree.append(t)
                    for a, b in combinations(sorted(fs), 2):
                        sh.add((a, b))
            share[t] = [(min(a, b), max(a, b)) in sh for a, b in self.pair_faces]
        self.order, self.par, self.share = order, par, share
        self.wedge_lists = wedge_rows
        self.wedge_tree = np.array(wedge_tree)

    @property
    def Wmat(self):
        if not hasattr(self, "_Wmat"):
            W = np.zeros((len(self.wedge_lists), self.ncorner))
            for i, cs in enumerate(self.wedge_lists):
                W[i, cs] = 1
            self._Wmat = W
        return self._Wmat

    # ------------------------------------------------------------------
    def geometry(self, V):
        """Local coordinates of the faces, angles, triangulations and hinge maps. V is already mirrored so that the faces face outward."""
        Q, ang, tris = [], [], []
        for f in self.faces:
            P = V[f]
            nrm = newell_normal(P)
            e1 = P[1] - P[0]
            e1 = e1 / np.linalg.norm(e1)
            e2 = np.cross(nrm, e1)
            q = np.stack([(P - P[0]) @ e1, (P - P[0]) @ e2], axis=1)
            Q.append(q)
            ang.append(interior_angles_2d(q))
            tris.append(triangulate_2d(q) if len(f) > 3 else [(0, 1, 2)])
        H = np.zeros((self.m, self.m, 3, 3))
        for e, (u, v) in enumerate(self.edges):
            a, b = self.edge_faces[e]
            for f, g in ((a, b), (b, a)):
                ff, gf = self.faces[f], self.faces[g]
                Pu, Pv = Q[f][ff.index(u)], Q[f][ff.index(v)]
                qu, qv = Q[g][gf.index(u)], Q[g][gf.index(v)]
                d1, d0 = Pv - Pu, qv - qu
                th = np.arctan2(d1[1], d1[0]) - np.arctan2(d0[1], d0[0])
                c, s = np.cos(th), np.sin(th)
                R = np.array([[c, -s], [s, c]])
                M = np.eye(3)
                M[:2, :2] = R
                M[:2, 2] = Pu - R @ qu
                H[f, g] = M
        return Q, ang, tris, H

    def evaluate(self, V, tol=1e-9, with_embed=True):
        V = np.asarray(V, float).copy()
        if signed_volume(V, self.faces) < 0:
            V[:, 0] *= -1
        Q, ang, tris, H = self.geometry(V)
        L = np.mean([np.linalg.norm(V[a] - V[b]) for a, b in self.edges])
        T, m = self.T, self.m
        M = np.zeros((T, m, 3, 3))
        M[:, 0] = np.eye(3)
        ar = np.arange(T)
        for s in range(1, m):
            g, f = self.order[:, s], self.par[:, s]
            M[ar, g] = np.einsum("tij,tjk->tik", M[ar, f], H[f, g])
        # triangles (homogeneous coordinates)
        TL = []
        for f in range(m):
            qh = np.hstack([Q[f], np.ones((len(Q[f]), 1))])
            for tr in tris[f]:
                TL.append(qh[list(tr)])
        TL = np.array(TL)                                  # (ntri, 3, 3)
        Pt = np.einsum("tnij,nkj->tnki", M[:, self.tri_face], TL)[..., :2]
        A = Pt[:, self.pI].reshape(-1, 3, 2)
        B = Pt[:, self.pJ].reshape(-1, 3, 2)
        dep = _sat(A, B).reshape(T, -1) / L
        maxdep = dep.max(1)
        # wedges
        corner = np.concatenate(ang)
        gaps = TWO_PI - self.Wmat @ corner
        wg = np.full(T, np.inf)
        np.minimum.at(wg, self.wedge_tree, gaps)
        sep = np.where(self.share, np.inf, -dep).min(1)
        clear = np.minimum(wg, sep)
        score = np.where(maxdep > tol, maxdep, -clear)
        out = dict(score=score, L=L, curvature=TWO_PI - _angle_sums(self, ang))
        if with_embed:
            out["embed"] = embed_margin_fast(self, V, Q, ang, tris)
        return out


def _angle_sums(ev, ang):
    s = np.zeros(ev.n)
    for f, fc in enumerate(ev.faces):
        for k, v in enumerate(fc):
            s[v] += ang[f][k]
    return s


def _sat(A, B):
    out = np.full(A.shape[0], np.inf)
    for Tm in (A, B):
        for i in range(3):
            d = Tm[:, (i + 1) % 3] - Tm[:, i]
            nrm = np.stack([-d[:, 1], d[:, 0]], axis=1)
            nrm /= np.linalg.norm(nrm, axis=1, keepdims=True) + 1e-300
            pa = np.einsum("nkj,nj->nk", A, nrm)
            pb = np.einsum("nkj,nj->nk", B, nrm)
            ov = np.minimum(pa.max(1), pb.max(1)) - np.maximum(pa.min(1), pb.min(1))
            out = np.minimum(out, ov)
    return out


def face_simple_margin(Q):
    """The margin by which the faces (counterclockwise) are simple polygons: the least distance between non-adjacent edges, and so on."""
    k = len(Q)
    L = np.mean([np.linalg.norm(Q[(i + 1) % k] - Q[i]) for i in range(k)])
    area = 0.5 * sum(Q[i, 0] * Q[(i + 1) % k, 1] - Q[(i + 1) % k, 0] * Q[i, 1] for i in range(k))
    if area <= 0:
        return -1.0
    mg = np.inf
    for i in range(k):
        for j in range(i + 1, k):
            if j == i + 1 or (i == 0 and j == k - 1):
                continue
            p1, q1, p2, q2 = Q[i], Q[(i + 1) % k], Q[j], Q[(j + 1) % k]
            if _seg_cross2(p1, q1, p2, q2):
                return -1.0
            mg = min(mg, _segdist2(p1, q1, p2, q2) / L)
    ang = interior_angles_2d(Q)
    mg = min(mg, np.min(ang), np.min(TWO_PI - ang), np.min(np.abs(ang - np.pi)))
    return mg


def _seg_cross2(p1, q1, p2, q2):
    def cr(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    d1, d2 = cr(p2, q2, p1), cr(p2, q2, q1)
    d3, d4 = cr(p1, q1, p2), cr(p1, q1, q2)
    return d1 * d2 < 0 and d3 * d4 < 0


def _segdist2(p1, q1, p2, q2):
    def pd(p, a, b):
        ab = b - a
        t = np.clip((p - a) @ ab / (ab @ ab), 0, 1)
        return np.linalg.norm(p - a - t * ab)
    return min(pd(p1, p2, q2), pd(q1, p2, q2), pd(p2, p1, q1), pd(q2, p1, q1))


def embed_margin_fast(ev, V, Q, ang, tris):
    mg = min(face_simple_margin(q) for q in Q)
    if mg < 0:
        return mg
    P = Poly.__new__(Poly)
    P.V, P.faces, P.n, P.m = V, ev.faces, ev.n, ev.m
    P.edges, P.edge_faces, P.ne = ev.edges, ev.edge_faces, ev.ne
    P.tris = tris
    P.normals = [newell_normal(V[f]) for f in ev.faces]
    P.L = np.mean([np.linalg.norm(V[a] - V[b]) for a, b in ev.edges])
    return min(mg, embedding_margin(P))
