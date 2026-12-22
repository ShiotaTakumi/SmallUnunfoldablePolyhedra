#!/usr/bin/env python3
"""Check that a polyhedron is a topologically convex polyhedron all of whose edge unfoldings overlap.

Usage:
    python3 check.py --all                      # the five polyhedra in polyhedra/
    python3 check.py polyhedra/Q.json           # one or more files
    python3 check.py -v polyhedra/Q.json        # also one line per edge unfolding

The exit status is 0 if every polyhedron given passes every check and every edge unfolding of it
overlaps, and 1 otherwise. Only the Python standard library is used (Python 3.8 or later).

What is checked, in this order (docs/verification.md explains each step):
  1. combinatorics (exact): every edge lies on exactly two faces, the faces are oriented
     consistently, the faces around every vertex form one cycle, V - E + F = 2, and the graph is
     3-connected. So the surface is a sphere and, by Steinitz's theorem, the graph is the graph of a
     convex polyhedron (the polyhedron is topologically convex).
  2. faces (exact rationals): every face is planar and a simple polygon with no straight angle, and
     the two faces at every edge are not coplanar. Every face is cut into triangles.
  3. embedding (exact rationals): two faces meet only in the edges and vertices they share, and the
     faces are oriented counterclockwise seen from outside (the signed volume is positive).
  4. angle sums (interval arithmetic): the sum of the face angles at every vertex, compared with 2*pi.
     As a note, whether some set of vertices has curvatures summing to a multiple of 2*pi; if none
     does, cutting along a forest other than a spanning tree never gives a flat piece either.
  5. edge unfoldings: every spanning tree of the dual graph is enumerated (their number is compared
     with the matrix-tree theorem), the faces are unfolded along it with interval arithmetic, and a
     witness of overlap is verified: a rational point that lies strictly inside one triangle of each
     of two different faces. Floating point is used only to find candidate points.
"""
import argparse
import itertools
import json
import math
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
EXAMPLES = ["Q", "CF7", "T7", "AT10", "ATS11"]


class CheckFailed(Exception):
    """The input is not a polyhedron of the kind this program checks."""


# --------------------------------------------------------------------------------------------
# Exact vectors (tuples of Fractions)

def vsub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def vdot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def vcross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def vlerp(a, b, t):
    return (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t)


def orient2(a, b, c):
    """Twice the signed area of the triangle abc in the plane (positive if counterclockwise)."""
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def on_segment2(a, b, p):
    """For p collinear with a and b: whether p lies on the closed segment ab."""
    return min(a[0], b[0]) <= p[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= p[1] <= max(a[1], b[1])


def segments_meet2(p1, p2, p3, p4):
    """Whether the closed segments p1p2 and p3p4 in the plane have a common point."""
    d1, d2 = orient2(p3, p4, p1), orient2(p3, p4, p2)
    d3, d4 = orient2(p1, p2, p3), orient2(p1, p2, p4)
    if d1 * d2 < 0 and d3 * d4 < 0:
        return True
    return ((d1 == 0 and on_segment2(p3, p4, p1)) or (d2 == 0 and on_segment2(p3, p4, p2))
            or (d3 == 0 and on_segment2(p1, p2, p3)) or (d4 == 0 and on_segment2(p1, p2, p4)))


def on_segment3(u, v, x):
    """Whether the point x lies on the closed segment uv in space."""
    d = vsub(v, u)
    w = vsub(x, u)
    return vcross(d, w) == (0, 0, 0) and 0 <= vdot(w, d) <= vdot(d, d)


# --------------------------------------------------------------------------------------------
# Interval arithmetic. An interval [lo, hi] is stored as two integers scaled by 2^PREC; every
# operation rounds outward, so the true value always lies inside.

PREC = 160
ONE = 1 << PREC


def _floor_div(a, b):
    return a // b


def _ceil_div(a, b):
    return -((-a) // b)


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    @staticmethod
    def of(q):
        """The smallest interval of this precision that contains the rational q."""
        q = Fraction(q)
        return I(_floor_div(q.numerator * ONE, q.denominator), _ceil_div(q.numerator * ONE, q.denominator))

    def __add__(self, o):
        o = o if isinstance(o, I) else I.of(o)
        return I(self.lo + o.lo, self.hi + o.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, o):
        o = o if isinstance(o, I) else I.of(o)
        return I(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        o = o if isinstance(o, I) else I.of(o)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return I(min(p) >> PREC, -((-max(p)) >> PREC))

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = o if isinstance(o, I) else I.of(o)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("interval division by an interval that contains 0")
        lows = [_floor_div(a * ONE, b) for a in (self.lo, self.hi) for b in (o.lo, o.hi)]
        highs = [_ceil_div(a * ONE, b) for a in (self.lo, self.hi) for b in (o.lo, o.hi)]
        return I(min(lows), max(highs))

    def __rtruediv__(self, o):
        return I.of(o) / self

    def sqrt(self):
        if self.lo < 0:
            raise ValueError("square root of an interval with a negative part")
        hi = 0 if self.hi == 0 else math.isqrt(self.hi * ONE - 1) + 1
        return I(math.isqrt(self.lo * ONE), hi)

    def positive(self):
        return self.lo > 0

    def negative(self):
        return self.hi < 0

    def mid(self):
        return (self.lo + self.hi) / (2 * ONE)

    def width(self):
        return (self.hi - self.lo) / ONE

    def __repr__(self):
        return "[%.17g, %.17g]" % (self.lo / ONE, self.hi / ONE)


def atan_I(z):
    """An interval that contains arctan(x) for every x in the interval z."""
    # arctan(x) = 2 arctan(x / (1 + sqrt(1 + x^2))); three times bring |x| below tan(pi/16) < 0.2.
    w = z
    for _ in range(3):
        w = w / ((w * w + 1).sqrt() + 1)
    m = max(abs(w.lo), abs(w.hi))
    if m * 4 >= ONE:
        raise ArithmeticError("argument reduction of arctan failed")
    n_terms = PREC // 4 + 2
    w2 = w * w
    s = I(0, 0)
    p = w
    for k in range(n_terms):
        term = p / (2 * k + 1)
        s = s + term if k % 2 == 0 else s - term
        p = p * w2
    # Alternating series: the remainder is at most the first omitted term, |w|^(2n+1) / (2n+1).
    r = Fraction(m, ONE) ** (2 * n_terms + 1) / (2 * n_terms + 1)
    s = s + I(-_ceil_div(r.numerator * ONE, r.denominator), _ceil_div(r.numerator * ONE, r.denominator))
    return s * 8


def _pi():
    # Machin's formula pi = 16 arctan(1/5) - 4 arctan(1/239).
    return atan_I(I.of(Fraction(1, 5))) * 16 - atan_I(I.of(Fraction(1, 239))) * 4


PI = _pi()
TWO_PI = PI * 2


def face_angle_I(c, s, nn):
    """The angle in (0, 2*pi) whose cosine and sine are proportional to c*sqrt(nn) and s.

    c and s are exact rationals and nn is the exact squared length of the face normal: for a corner
    with edge vectors u (to the previous vertex) and w (to the next one), c = u.w and
    s = (w x u).n, so that cos = c / (|u||w|) and sin = s / (|u||w||n|).
    """
    if s == 0:
        raise CheckFailed("a face has a straight or zero angle")
    if s < 0:
        return TWO_PI - face_angle_I(c, -s, nn)
    if c == 0:
        return PI * Fraction(1, 2)
    ratio = I.of(Fraction(s) / abs(c)) / I.of(nn).sqrt()   # tangent of the angle (or of pi minus it)
    a = atan_I(ratio)
    return a if c > 0 else PI - a


# --------------------------------------------------------------------------------------------
# Input

def parse_number(x, what):
    if isinstance(x, bool) or isinstance(x, float):
        raise CheckFailed("%s: coordinates must be integers or strings such as \"3/2\", not %r" % (what, x))
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, str):
        try:
            return Fraction(x)
        except ValueError:
            pass
    raise CheckFailed("%s: cannot read the coordinate %r" % (what, x))


class Polyhedron:
    def __init__(self, data, source="(input)"):
        self.source = source
        self.name = data.get("name", os.path.splitext(os.path.basename(source))[0])
        try:
            raw_v = data["vertices"]
            raw_f = data["faces"]
        except KeyError as e:
            raise CheckFailed("missing key %s" % e)
        self.V = [tuple(parse_number(x, "vertex %d" % i) for x in p) for i, p in enumerate(raw_v)]
        if any(len(p) != 3 for p in self.V):
            raise CheckFailed("every vertex must have three coordinates")
        self.F = [list(f) for f in raw_f]
        n = len(self.V)
        self.labels = data.get("vertex_labels") or [str(i) for i in range(n)]
        if len(self.labels) != n:
            raise CheckFailed("vertex_labels has %d entries for %d vertices" % (len(self.labels), n))

    @staticmethod
    def load(path):
        with open(path, encoding="utf-8") as fh:
            return Polyhedron(json.load(fh), path)

    def vname(self, v):
        return self.labels[v]

    def fname(self, i):
        return "".join(self.labels[v] for v in self.F[i]) if all(len(x) == 1 for x in self.labels) \
            else "(" + ",".join(self.labels[v] for v in self.F[i]) + ")"


# --------------------------------------------------------------------------------------------
# Step 1: combinatorics

def check_combinatorics(P):
    V, F = P.V, P.F
    n = len(V)
    if n < 4 or len(F) < 4:
        raise CheckFailed("a polyhedron needs at least 4 vertices and 4 faces")
    for i, f in enumerate(F):
        if len(f) < 3:
            raise CheckFailed("face %d has fewer than 3 vertices" % i)
        if any((not isinstance(v, int)) or isinstance(v, bool) or v < 0 or v >= n for v in f):
            raise CheckFailed("face %d refers to a vertex that does not exist" % i)
        if len(set(f)) != len(f):
            raise CheckFailed("face %d repeats a vertex" % i)
    unused = set(range(n)) - set(itertools.chain.from_iterable(F))
    if unused:
        raise CheckFailed("vertex %s lies on no face" % P.vname(min(unused)))

    directed = {}
    for i, f in enumerate(F):
        for k in range(len(f)):
            e = (f[k], f[(k + 1) % len(f)])
            if e in directed:
                raise CheckFailed("the directed edge %s%s occurs in two faces: the faces are not oriented "
                                  "consistently, or an edge lies on more than two faces"
                                  % (P.vname(e[0]), P.vname(e[1])))
            directed[e] = i
    for (u, v) in directed:
        if (v, u) not in directed:
            raise CheckFailed("the edge %s%s lies on only one face" % (P.vname(u), P.vname(v)))
    edges = sorted({(min(u, v), max(u, v)) for (u, v) in directed})

    for v in range(n):
        around = [i for i, f in enumerate(F) if v in f]
        start = cur = around[0]
        seen = {start}
        while True:
            f = F[cur]
            nxt = f[(f.index(v) + 1) % len(f)]
            cur = directed[(nxt, v)]
            if cur == start:
                break
            seen.add(cur)
        if len(seen) != len(around):
            raise CheckFailed("the faces around vertex %s do not form a single cycle" % P.vname(v))

    adj = {v: set() for v in range(n)}
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)

    def connected(removed):
        rest = [v for v in range(n) if v not in removed]
        seen = {rest[0]}
        stack = [rest[0]]
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in removed and y not in seen:
                    seen.add(y)
                    stack.append(y)
        return len(seen) == len(rest)

    if not connected(()):
        raise CheckFailed("the surface is not connected")
    euler = n - len(edges) + len(F)
    if euler != 2:
        raise CheckFailed("V - E + F = %d, not 2: the surface is not a sphere" % euler)
    for a, b in itertools.combinations(range(n), 2):
        if not connected((a, b)):
            raise CheckFailed("the graph is not 3-connected: removing %s and %s disconnects it"
                              % (P.vname(a), P.vname(b)))
    P.directed = directed
    P.edges = edges
    # Dual graph: one dual edge for each edge of the polyhedron, joining the two faces on it.
    P.dual = [(min(directed[(u, v)], directed[(v, u)]), max(directed[(u, v)], directed[(v, u)]), (u, v))
              for (u, v) in edges]


# --------------------------------------------------------------------------------------------
# Step 2: faces

def newell(points):
    n = (Fraction(0), Fraction(0), Fraction(0))
    for k in range(len(points)):
        c = vcross(points[k], points[(k + 1) % len(points)])
        n = (n[0] + c[0], n[1] + c[1], n[2] + c[2])
    return n


def triangulate(q):
    """Ear clipping of a simple counterclockwise polygon q (exact 2D points): index triples."""
    idx = list(range(len(q)))
    out = []
    while len(idx) > 3:
        for t in range(len(idx)):
            i0, i1, i2 = idx[t - 1], idx[t], idx[(t + 1) % len(idx)]
            if orient2(q[i0], q[i1], q[i2]) <= 0:
                continue
            blocked = False
            for j in idx:
                if j in (i0, i1, i2):
                    continue
                if (orient2(q[i0], q[i1], q[j]) >= 0 and orient2(q[i1], q[i2], q[j]) >= 0
                        and orient2(q[i2], q[i0], q[j]) >= 0):
                    blocked = True
                    break
            if not blocked:
                out.append((i0, i1, i2))
                idx.pop(t)
                break
        else:
            raise CheckFailed("a face could not be cut into triangles")
    out.append(tuple(idx))
    return out


def check_faces(P):
    V, F = P.V, P.F
    P.normal, P.triangles, P.convex = [], [], []
    for i, f in enumerate(F):
        pts = [V[v] for v in f]
        n = newell(pts)
        if n == (0, 0, 0):
            raise CheckFailed("face %s has zero area" % P.fname(i))
        if any(vdot(n, vsub(p, pts[0])) != 0 for p in pts):
            raise CheckFailed("face %s is not planar" % P.fname(i))
        k = max(range(3), key=lambda j: abs(n[j]))
        a, b = (k + 1) % 3, (k + 2) % 3
        q = [(p[a], p[b]) for p in pts]          # counterclockwise if n[k] > 0
        order = list(range(len(f))) if n[k] > 0 else list(range(len(f)))[::-1]
        qc = [q[j] for j in order]                # counterclockwise
        m = len(qc)
        for j in range(m):
            if orient2(qc[j - 1], qc[j], qc[(j + 1) % m]) == 0:
                raise CheckFailed("face %s has a straight angle (or folds back) at %s"
                                  % (P.fname(i), P.vname(f[order[j]])))
        for j1 in range(m):
            for j2 in range(j1 + 2, m):
                if j1 == 0 and j2 == m - 1:
                    continue
                if segments_meet2(qc[j1], qc[(j1 + 1) % m], qc[j2], qc[(j2 + 1) % m]):
                    raise CheckFailed("face %s is not a simple polygon" % P.fname(i))
        convex = all(orient2(qc[j - 1], qc[j], qc[(j + 1) % m]) > 0 for j in range(m))
        tris = []
        for t in triangulate(qc):
            tri = [order[j] for j in t]           # positions in the face
            A, B, C = (pts[j] for j in tri)
            if vdot(vcross(vsub(B, A), vsub(C, A)), n) < 0:
                tri = [tri[0], tri[2], tri[1]]
            tris.append(tuple(tri))
        P.normal.append(n)
        P.triangles.append(tris)
        P.convex.append(convex)
    for f, g, (u, v) in P.dual:
        if vcross(P.normal[f], P.normal[g]) == (0, 0, 0):
            raise CheckFailed("the two faces at the edge %s%s lie in one plane" % (P.vname(u), P.vname(v)))


# --------------------------------------------------------------------------------------------
# Step 3: embedding

def _cut(tri, n, p0):
    """The points of the triangle tri (3 exact points) that lie on the plane n.(x - p0) = 0."""
    d = [vdot(n, vsub(x, p0)) for x in tri]
    if all(x > 0 for x in d) or all(x < 0 for x in d):
        return []
    pts = [tri[j] for j in range(3) if d[j] == 0]
    for j in range(3):
        k = (j + 1) % 3
        if d[j] * d[k] < 0:
            pts.append(vlerp(tri[j], tri[k], d[j] / (d[j] - d[k])))
    return pts


def check_embedding(P):
    V, F = P.V, P.F
    volume = Fraction(0)
    for f in F:
        for k in range(1, len(f) - 1):
            volume += vdot(V[f[0]], vcross(V[f[k]], V[f[k + 1]]))
    if volume <= 0:
        raise CheckFailed("the signed volume is not positive: the faces must be listed counterclockwise "
                          "seen from outside")
    P.volume = volume / 6
    tri3 = [[tuple(V[F[i][j]] for j in t) for t in P.triangles[i]] for i in range(len(F))]
    edge_sets = [{(min(f[k], f[(k + 1) % len(f)]), max(f[k], f[(k + 1) % len(f)])) for k in range(len(f))}
                 for f in F]
    for f, g in itertools.combinations(range(len(F)), 2):
        nf, ng = P.normal[f], P.normal[g]
        pf, pg = V[F[f][0]], V[F[g][0]]
        line = vcross(nf, ng)
        if line == (0, 0, 0):
            if vdot(nf, vsub(pg, pf)) == 0:
                raise CheckFailed("faces %s and %s lie in one plane; this program does not handle that"
                                  % (P.fname(f), P.fname(g)))
            continue
        common_points = [V[v] for v in set(F[f]) & set(F[g])]
        common_segments = [(V[u], V[v]) for (u, v) in edge_sets[f] & edge_sets[g]]

        def allowed(x, y):
            if x == y:
                return x in common_points or any(on_segment3(u, v, x) for u, v in common_segments)
            return any(on_segment3(u, v, x) and on_segment3(u, v, y) for u, v in common_segments)

        for t1 in tri3[f]:
            s1 = _cut(t1, ng, pg)
            if not s1:
                continue
            for t2 in tri3[g]:
                s2 = _cut(t2, nf, pf)
                if not s2:
                    continue
                key = lambda x: vdot(line, x)
                a1, b1 = min(s1, key=key), max(s1, key=key)
                a2, b2 = min(s2, key=key), max(s2, key=key)
                lo = a1 if key(a1) >= key(a2) else a2
                hi = b1 if key(b1) <= key(b2) else b2
                if key(lo) > key(hi):
                    continue
                if not allowed(lo, hi):
                    raise CheckFailed("faces %s and %s meet outside the edges and vertices they share"
                                      % (P.fname(f), P.fname(g)))


# --------------------------------------------------------------------------------------------
# Step 4: angle sums

def angle_sums(P):
    V, F = P.V, P.F
    sums = [I(0, 0) for _ in V]
    for i, f in enumerate(F):
        n = P.normal[i]
        nn = vdot(n, n)
        for k, v in enumerate(f):
            u = vsub(V[f[k - 1]], V[v])
            w = vsub(V[f[(k + 1) % len(f)]], V[v])
            sums[v] = sums[v] + face_angle_I(vdot(u, w), vdot(vcross(w, u), n), nn)
    curvature = []
    for s in sums:
        d = TWO_PI - s
        curvature.append("positive" if d.positive() else "negative" if d.negative() else "undecided")
    P.angle_sums, P.curvature = sums, curvature


def forests_excluded(P):
    """Whether no nonempty proper set of vertices has curvatures summing to a multiple of 2*pi.

    If so, cutting along a forest that is not a spanning tree never gives a flat piece: a vertex
    that is not cut would have to be flat, and around each component of the cut the curvatures of
    its vertices would have to sum to a multiple of 2*pi. So every edge unfolding cuts along a
    spanning tree even if cuts along forests are allowed. Returns (True, None) or (False, subset).
    """
    n = len(P.V)
    curv = [TWO_PI - s for s in P.angle_sums]
    for size in range(1, n):
        for subset in itertools.combinations(range(n), size):
            total = I(0, 0)
            for v in subset:
                total = total + curv[v]
            k0 = math.floor(total.mid() / (2 * math.pi))
            for k in range(k0 - 1, k0 + 3):
                d = total - TWO_PI * k
                if not (d.positive() or d.negative()):
                    return False, subset
    return True, None


# --------------------------------------------------------------------------------------------
# Step 5: edge unfoldings

def spanning_trees(n, dual):
    """Every spanning tree of the dual graph, as a tuple of indices into dual."""
    m = len(dual)
    out = []
    chosen = []

    def rec(k, comp):
        if len(chosen) == n - 1:
            out.append(tuple(chosen))
            return
        if m - k < n - 1 - len(chosen):
            return
        f, g, _ = dual[k]
        if comp[f] != comp[g]:
            old, new = comp[g], comp[f]
            merged = [new if c == old else c for c in comp]
            chosen.append(k)
            rec(k + 1, merged)
            chosen.pop()
        rec(k + 1, comp)

    rec(0, list(range(n)))
    return out


def count_spanning_trees(n, dual):
    """The matrix-tree theorem: the number of spanning trees, by an exact determinant."""
    L = [[Fraction(0)] * n for _ in range(n)]
    for f, g, _ in dual:
        L[f][f] += 1
        L[g][g] += 1
        L[f][g] -= 1
        L[g][f] -= 1
    M = [row[1:] for row in L[1:]]
    det = Fraction(1)
    size = n - 1
    for c in range(size):
        piv = next((r for r in range(c, size) if M[r][c] != 0), None)
        if piv is None:
            return 0
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            det = -det
        det *= M[c][c]
        for r in range(c + 1, size):
            if M[r][c] != 0:
                factor = M[r][c] / M[c][c]
                M[r] = [M[r][j] - factor * M[c][j] for j in range(size)]
    return int(det)


def local_frames(P):
    """Coordinates of every face in its own plane (intervals), counterclockwise seen from outside."""
    frames = []
    for i, f in enumerate(P.F):
        pts = [P.V[v] for v in f]
        n = P.normal[i]
        e = vsub(pts[1], pts[0])
        se = I.of(vdot(e, e)).sqrt()
        sen = se * I.of(vdot(n, n)).sqrt()
        loc = {}
        for v, p in zip(f, pts):
            r = vsub(p, pts[0])
            loc[v] = (I.of(vdot(r, e)) / se, I.of(vdot(vcross(e, r), n)) / sen)
        frames.append(loc)
    return frames


def unfold(P, frames, tree):
    """Place the faces in the plane along the dual spanning tree: {face: {vertex: (x, y)}}."""
    adj = {i: [] for i in range(len(P.F))}
    for k in tree:
        f, g, e = P.dual[k]
        adj[f].append((g, e))
        adj[g].append((f, e))
    pos = {0: dict(frames[0])}
    stack = [0]
    while stack:
        g = stack.pop()
        for h, (u, v) in adj[g]:
            if h in pos:
                continue
            ap, bp = pos[g][u], pos[g][v]
            ac, bc = frames[h][u], frames[h][v]
            dpx, dpy = bp[0] - ap[0], bp[1] - ap[1]
            dcx, dcy = bc[0] - ac[0], bc[1] - ac[1]
            l2 = I.of(vdot(vsub(P.V[v], P.V[u]), vsub(P.V[v], P.V[u])))
            cs = (dpx * dcx + dpy * dcy) / l2
            sn = (dcx * dpy - dcy * dpx) / l2
            placed = {}
            for x, (lx, ly) in frames[h].items():
                rx, ry = lx - ac[0], ly - ac[1]
                placed[x] = (ap[0] + cs * rx - sn * ry, ap[1] + sn * rx + cs * ry)
            pos[h] = placed
            stack.append(h)
    return pos


def _clip(subject, clipper):
    """Sutherland-Hodgman: the intersection of two counterclockwise convex polygons (floats)."""
    out = subject
    for k in range(len(clipper)):
        p, q = clipper[k], clipper[(k + 1) % len(clipper)]
        inp, out = out, []
        if not inp:
            return []
        for j in range(len(inp)):
            s, t = inp[j], inp[(j + 1) % len(inp)]
            ds = (q[0] - p[0]) * (s[1] - p[1]) - (q[1] - p[1]) * (s[0] - p[0])
            dt = (q[0] - p[0]) * (t[1] - p[1]) - (q[1] - p[1]) * (t[0] - p[0])
            if ds >= 0:
                out.append(s)
            if ds * dt < 0:
                out.append((s[0] + (t[0] - s[0]) * ds / (ds - dt), s[1] + (t[1] - s[1]) * ds / (ds - dt)))
    return out


def _area_centroid(poly):
    a = cx = cy = 0.0
    for k in range(len(poly)):
        x0, y0 = poly[k]
        x1, y1 = poly[(k + 1) % len(poly)]
        c = x0 * y1 - x1 * y0
        a += c
        cx += (x0 + x1) * c
        cy += (y0 + y1) * c
    if a <= 0:
        return 0.0, None
    return a / 2, (cx / (3 * a), cy / (3 * a))


def _strictly_inside(tri, w):
    """Whether the rational point w lies strictly inside the counterclockwise interval triangle tri."""
    wx, wy = I.of(w[0]), I.of(w[1])
    for k in range(3):
        a, b = tri[k], tri[(k + 1) % 3]
        if not ((b[0] - a[0]) * (wy - a[1]) - (b[1] - a[1]) * (wx - a[0])).positive():
            return False
    return True


def find_witness(P, pos, tries=12):
    """A verified witness of overlap: (face f, face g, rational point), or (None, reason)."""
    tris = {}
    for i, placed in pos.items():
        f = P.F[i]
        tris[i] = [tuple(placed[f[j]] for j in t) for t in P.triangles[i]]
    cands = []
    for f, g in itertools.combinations(sorted(pos), 2):
        for t1 in tris[f]:
            p1 = [(x.mid(), y.mid()) for x, y in t1]
            for t2 in tris[g]:
                p2 = [(x.mid(), y.mid()) for x, y in t2]
                area, c = _area_centroid(_clip(p1, p2))
                if c is not None and area > 1e-12:
                    cands.append((area, f, g, t1, t2, c))
    if not cands:
        return None, "no overlap found in floating point"
    cands.sort(key=lambda x: -x[0])
    for area, f, g, t1, t2, c in cands[:tries]:
        w = (Fraction(c[0]), Fraction(c[1]))
        if _strictly_inside(t1, w) and _strictly_inside(t2, w):
            return (f, g, w), None
    return None, "overlap in floating point, but no witness could be verified"


# --------------------------------------------------------------------------------------------
# Driver

def analyse(P, verbose=False, out=print):
    """Run every check on P. Returns a dict of results; raises CheckFailed on an invalid input."""
    check_combinatorics(P)
    check_faces(P)
    check_embedding(P)
    angle_sums(P)
    P.forests_excluded, P.forest_subset = forests_excluded(P)
    trees = spanning_trees(len(P.F), P.dual)
    expected = count_spanning_trees(len(P.F), P.dual)
    if len(trees) != expected:
        raise CheckFailed("enumerated %d spanning trees, but the matrix-tree theorem gives %d"
                          % (len(trees), expected))
    frames = local_frames(P)
    overlapping, failures, widest = 0, [], 0.0
    for t in trees:
        pos = unfold(P, frames, t)
        widest = max(widest, max(c.width() for placed in pos.values() for xy in placed.values() for c in xy))
        wit, reason = find_witness(P, pos)
        joined = " ".join(P.vname(P.dual[k][2][0]) + P.vname(P.dual[k][2][1]) for k in t)
        if wit is None:
            failures.append((t, reason))
            if verbose:
                out("    joined along %-30s  %s" % (joined, reason))
            continue
        overlapping += 1
        if verbose:
            f, g, w = wit
            out("    joined along %-30s  %s and %s overlap at (%.6f, %.6f)"
                % (joined, P.fname(f), P.fname(g), float(w[0]), float(w[1])))
    return {"trees": len(trees), "overlapping": overlapping, "failures": failures, "widest": widest}


def degrees(iv):
    return iv.mid() * 180 / math.pi


def shown_path(path):
    """The path relative to this directory for the files in it, and as given otherwise."""
    full = os.path.abspath(path)
    return os.path.relpath(full, HERE) if full.startswith(HERE + os.sep) else path


def report(P, verbose=False, out=print):
    out("%s  (%s)" % (P.name, shown_path(P.source)))
    try:
        res = analyse(P, verbose, out)
    except CheckFailed as e:
        out("  FAIL  %s" % e)
        return False
    sizes = {}
    for f in P.F:
        sizes[len(f)] = sizes.get(len(f), 0) + 1
    kinds = ", ".join("%d %s%s" % (c, {3: "triangle", 4: "quadrilateral"}.get(k, "%d-gon" % k), "" if c == 1 else "s")
                      for k, c in sorted(sizes.items()))
    nonconvex = [P.fname(i) for i in range(len(P.F)) if not P.convex[i]]
    out("  %d vertices, %d edges, %d faces (%s)" % (len(P.V), len(P.edges), len(P.F), kinds))
    out("  non-convex faces: %s" % (", ".join(nonconvex) if nonconvex else "none"))
    out("  PASS  combinatorics: closed surface, consistently oriented, V - E + F = 2, 3-connected graph")
    out("  PASS  faces: planar, simple, no straight angles, no two faces at an edge in one plane")
    out("  PASS  embedding: faces meet only in shared edges and vertices; signed volume %s > 0"
        % P.volume)
    sums = ", ".join("%s %.3f" % (P.vname(v), degrees(s)) for v, s in enumerate(P.angle_sums))
    out("  angle sums in degrees: %s" % sums)
    neg = [P.vname(v) for v, c in enumerate(P.curvature) if c == "negative"]
    und = [P.vname(v) for v, c in enumerate(P.curvature) if c == "undecided"]
    out("  negative curvature (angle sum > 360, interval arithmetic): %s (%d)" % (", ".join(neg) or "none", len(neg)))
    if und:
        out("  curvature not decided at: %s" % ", ".join(und))
    if P.forests_excluded:
        out("  note  no set of vertices other than all of them has curvatures summing to a multiple of 360,")
        out("        so cutting along a forest other than a spanning tree never gives a flat piece")
    else:
        out("  note  the curvatures of %s may sum to a multiple of 360; cuts along forests are not excluded"
            % ", ".join(P.vname(v) for v in P.forest_subset))
    out("  spanning trees of the dual graph: %d (the matrix-tree theorem gives the same number)" % res["trees"])
    ok = res["overlapping"] == res["trees"]
    out("  %s  edge unfoldings with a verified witness of overlap: %d / %d   (widest interval %.1e)"
        % ("PASS" if ok else "FAIL", res["overlapping"], res["trees"], res["widest"]))
    for t, reason in res["failures"][:5]:
        joined = " ".join(P.vname(P.dual[k][2][0]) + P.vname(P.dual[k][2][1]) for k in t)
        out("        joined along %s: %s" % (joined, reason))
    if len(res["failures"]) > 5:
        out("        ... and %d more" % (len(res["failures"]) - 5))
    if ok:
        out("  RESULT  %s is a topologically convex polyhedron, and every edge unfolding of it overlaps." % P.name)
    else:
        out("  RESULT  not shown: some edge unfoldings were not shown to overlap.")
    return ok


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("files", nargs="*", help="JSON files (see docs/format.md)")
    ap.add_argument("--all", action="store_true", help="check the five polyhedra in polyhedra/")
    ap.add_argument("-v", "--verbose", action="store_true", help="one line per edge unfolding")
    args = ap.parse_args(argv)
    files = list(args.files)
    if args.all:
        files += [os.path.join(HERE, "polyhedra", name + ".json") for name in EXAMPLES]
    if not files:
        ap.error("give JSON files or --all")
    ok = True
    for k, path in enumerate(files):
        if k:
            print()
        try:
            P = Polyhedron.load(path)
        except (OSError, ValueError, CheckFailed) as e:
            print("%s\n  FAIL  %s" % (path, e))
            ok = False
            continue
        ok = report(P, args.verbose) and ok
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
