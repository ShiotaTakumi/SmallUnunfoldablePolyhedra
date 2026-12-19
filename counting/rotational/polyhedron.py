"""A polyhedron with exact (rational) coordinates.

  - Faces are numbered in the order of the input. The vertices of every face are kept
    counterclockwise seen from outside (two faces traverse a shared edge in opposite directions, and
    the signed volume is positive); a face given the other way round is reversed as
    (v0, v1, ..., vk-1) -> (v0, vk-1, ..., v1).
  - Edges are numbered in the lexicographic order of the pairs (min, max) of their end vertices.
    The same numbers are used in the files written for the ZDD program.
  - Coordinates are rationals: integers or strings "p/q".

Input: the JSON format of polyhedra/ (docs/format.md), with the keys "vertices" and "faces".
"""
import json
from fractions import Fraction
from math import gcd

from .field import SqrtContext


def sub(a, b):
    return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def newell(P):
    """Twice the vector area of a polygon (Newell's method; exactly normal to a planar polygon)."""
    n = [Fraction(0)] * 3
    k = len(P)
    for i in range(k):
        a, b = P[i], P[(i + 1) % k]
        n[0] += (a[1] - b[1]) * (a[2] + b[2])
        n[1] += (a[2] - b[2]) * (a[0] + b[0])
        n[2] += (a[0] - b[0]) * (a[1] + b[1])
    return n


def integer_direction(v):
    """The integer vector with coprime entries in the direction of a rational vector."""
    den = 1
    for x in v:
        den = den * x.denominator // gcd(den, x.denominator)
    w = [int(x * den) for x in v]
    g = 0
    for x in w:
        g = gcd(g, abs(x))
    return [x // g for x in w]


class Polyhedron:
    def __init__(self, V, faces, names=None):
        self.V = [[Fraction(c) for c in p] for p in V]
        self.n = len(self.V)
        self.names = list(names) if names else [str(i) for i in range(self.n)]
        self.faces = [list(f) for f in faces]
        self.m = len(self.faces)
        self.reversed = self._orient()
        self._edges()
        self._geometry()

    @classmethod
    def load(cls, path):
        with open(path, encoding="utf-8") as fh:
            d = json.load(fh)
        return cls(d["vertices"], d["faces"], d.get("vertex_labels"))

    # ------------------------------------------------------------------ combinatorics
    def _orient(self):
        owner = {}
        for f, vs in enumerate(self.faces):
            for t in range(len(vs)):
                a, b = vs[t], vs[(t + 1) % len(vs)]
                owner.setdefault((min(a, b), max(a, b)), []).append(f)
        if any(len(x) != 2 for x in owner.values()):
            raise ValueError("every edge must belong to exactly two faces")
        done = [False] * self.m
        done[0] = True
        stack = [0]
        while stack:
            f = stack.pop()
            vs = list(self.faces[f])
            for t in range(len(vs)):
                a, b = vs[t], vs[(t + 1) % len(vs)]
                for g in owner[(min(a, b), max(a, b))]:
                    if g == f or done[g]:
                        continue
                    ws = self.faces[g]
                    if any(ws[s] == a and ws[(s + 1) % len(ws)] == b for s in range(len(ws))):
                        self.faces[g] = [ws[0]] + ws[1:][::-1]
                    done[g] = True
                    stack.append(g)
        if not all(done):
            raise ValueError("the dual graph is not connected")
        vol = Fraction(0)
        for vs in self.faces:
            for t in range(1, len(vs) - 1):
                vol += dot(self.V[vs[0]], cross(self.V[vs[t]], self.V[vs[t + 1]]))
        if vol < 0:
            self.faces = [[vs[0]] + vs[1:][::-1] for vs in self.faces]
            return True
        return False

    def _edges(self):
        keys = sorted({(min(vs[t], vs[(t + 1) % len(vs)]), max(vs[t], vs[(t + 1) % len(vs)]))
                       for vs in self.faces for t in range(len(vs))})
        self.edges = keys                                   # edge e = (u, v) with u < v
        self.edge_id = {k: i for i, k in enumerate(keys)}
        self.edge_faces = [[None, None] for _ in keys]      # [the face that runs u -> v, the face that runs v -> u]
        self.side_edge = []                                 # the number of the edge verts[t] -> verts[t+1] of face f
        for f, vs in enumerate(self.faces):
            row = []
            for t in range(len(vs)):
                a, b = vs[t], vs[(t + 1) % len(vs)]
                e = self.edge_id[(min(a, b), max(a, b))]
                self.edge_faces[e][0 if a < b else 1] = f
                row.append(e)
            self.side_edge.append(row)
        self.adj = [[] for _ in range(self.m)]              # the neighbours of face f: (edge, face), in the order of its edges
        for f in range(self.m):
            for e in self.side_edge[f]:
                a, b = self.edge_faces[e]
                self.adj[f].append((e, b if a == f else a))
        self.ne = len(self.edges)

    # ------------------------------------------------------------------ geometry
    def _geometry(self):
        # outward integer normals of the faces, and planarity
        self.normal = []
        self.planar = True
        for vs in self.faces:
            P = [self.V[v] for v in vs]
            n = integer_direction(newell(P))
            self.normal.append(n)
            for p in P:
                if dot(sub(p, P[0]), n) != 0:
                    self.planar = False
        self.N = [dot(n, n) for n in self.normal]           # |n_f|^2, an integer
        self.sqrt_ctx = SqrtContext(self.N)
        self.sqrtN = [self.sqrt_ctx.sqrt(N) for N in self.N]
        self.tris = [self._triangulate(f) for f in range(self.m)]

    def orient3(self, f, a, b, c):
        """Positive if a -> b -> c turns counterclockwise in the plane of face f, seen from outside. Exact."""
        return dot(self.normal[f], cross(sub(b, a), sub(c, a)))

    def _triangulate(self, f):
        """Ear clipping (exact). A triangle is a triple of vertex numbers, counterclockwise seen from outside."""
        idx = list(self.faces[f])
        P = self.V
        out = []
        while len(idx) > 3:
            m = len(idx)
            for t in range(m):
                i0, i1, i2 = idx[t - 1], idx[t], idx[(t + 1) % m]
                if self.orient3(f, P[i0], P[i1], P[i2]) <= 0:
                    continue
                ear = True
                for j in idx:
                    if j in (i0, i1, i2):
                        continue
                    if (self.orient3(f, P[i0], P[i1], P[j]) >= 0 and self.orient3(f, P[i1], P[i2], P[j]) >= 0
                            and self.orient3(f, P[i2], P[i0], P[j]) >= 0):
                        ear = False
                        break
                if ear:
                    out.append((i0, i1, i2))
                    idx.pop(t)
                    break
            else:
                raise ValueError(f"ear clipping failed on face {f}")
        out.append(tuple(idx))
        return out
