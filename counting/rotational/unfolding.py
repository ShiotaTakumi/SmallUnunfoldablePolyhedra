"""Exact placement of a path partial unfolding. The first face f_0 stays where it is in space; the
faces of the path are turned about their hinges into the plane of f_0. Coordinates are kept as
intervals (mpmath.iv) and, only when they are needed, exactly (field.QF).

The rotation about a hinge: the rotation Rot about the shared edge e = v - u of face p (the previous
face of the path) and face g that takes the outward unit normal of g to that of p (for a consistently
oriented polyhedron this puts g on the other side of the shared edge):

    Rot = c I + S [e]_x + (1 - c) e e^T / |e|^2,
    c = (n_p . n_g) / (|n_p| |n_g|),   S = e . (n_g x n_p) / (|e|^2 |n_p| |n_g|)

The normals n_p and n_g are integer vectors, so the only irrational number is
1 / (|n_p| |n_g|) = sqrt(N_p) sqrt(N_g) / (N_p N_g). The map R(x) = Rot (x - u) + u is composed along
the path, M_j = M_{j-1} o R_j.

Coordinates in the plane of f_0: with p0 = vertex 0 of f_0, a = vertex 1 - p0, and b = a vertex - p0
independent of a (oriented so that (a x b) . n_0 > 0), the point x = p0 + alpha a + beta b has the
coordinates (alpha, beta). These are rational linear functions, and they preserve orientation
(counterclockwise stays counterclockwise).
"""
from fractions import Fraction

from mpmath import iv

from .field import QF
from .polyhedron import cross, dot, sub


def _ivq(x):
    x = Fraction(x)
    return iv.mpf(x.numerator) / x.denominator


def _matmul(A, B):
    return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j] for j in range(3)] for i in range(3)]


def _matvec(A, x):
    return [A[i][0] * x[0] + A[i][1] * x[1] + A[i][2] * x[2] for i in range(3)]


class Point:
    """A point of the unfolding: iv is the interval pair (alpha, beta); exact() gives the exact pair (two QF)."""

    __slots__ = ("iv", "_exact", "_getter", "vertex", "depth")

    def __init__(self, ivxy, getter, vertex, depth):
        self.iv = ivxy
        self._exact = None
        self._getter = getter
        self.vertex = vertex
        self.depth = depth

    def exact(self):
        if self._exact is None:
            self._exact = self._getter()
        return self._exact


def same_point(P, X):
    """Whether P and X are exactly the same point."""
    for t in range(2):
        if P.iv[t].b < X.iv[t].a or X.iv[t].b < P.iv[t].a:
            return False
    pe, xe = P.exact(), X.exact()
    return (pe[0] - xe[0]).is_zero() and (pe[1] - xe[1]).is_zero()


class Stats:
    exact_orient = 0     # orientations that the intervals did not decide and that were computed exactly
    exact_zero = 0       # those of them that were 0 (including 0 because of the same point)


def orient_sign(P, Q, X):
    """The exact sign of the orientation P -> Q -> X: first by intervals; if undecided, whether two of
    the points are the same; finally by exact arithmetic in the field."""
    v = (Q.iv[0] - P.iv[0]) * (X.iv[1] - P.iv[1]) - (Q.iv[1] - P.iv[1]) * (X.iv[0] - P.iv[0])
    if v.a > 0:
        return 1
    if v.b < 0:
        return -1
    Stats.exact_orient += 1
    if same_point(P, X) or same_point(Q, X):
        Stats.exact_zero += 1
        return 0
    p, q, x = P.exact(), Q.exact(), X.exact()
    w = (q[0] - p[0]) * (x[1] - p[1]) - (q[1] - p[1]) * (x[0] - p[0])
    s = w.sign()
    if s == 0:
        Stats.exact_zero += 1
    return s


class PathUnfolder:
    """Extends a path from the face base and keeps the placement of each face (as intervals and, when needed, exactly)."""

    def __init__(self, P, base):
        self.P = P
        vs = P.faces[base]
        V = P.V
        self.p0 = V[vs[0]]
        a = sub(V[vs[1]], self.p0)
        n0 = P.normal[base]
        b = None
        for v in vs[2:]:
            c = sub(V[v], self.p0)
            s = dot(n0, cross(a, c))
            if s != 0:
                b = c if s > 0 else [-x for x in c]
                break
        aa, ab, bb = dot(a, a), dot(a, b), dot(b, b)
        D = aa * bb - ab * ab
        self.a, self.b = a, b
        self.ra = [(a[i] * bb - b[i] * ab) / D for i in range(3)]     # alpha = ra . (x - p0)
        self.rb = [(b[i] * aa - a[i] * ab) / D for i in range(3)]     # beta = rb . (x - p0)
        self.ra_iv = [_ivq(x) for x in self.ra]
        self.rb_iv = [_ivq(x) for x in self.rb]
        one, zero = Fraction(1), Fraction(0)
        I3 = [[one if i == j else zero for j in range(3)] for i in range(3)]
        # the state at depth j: face, hinge, (A, t) as intervals, and (A, t) exactly or None
        self.faces = [base]
        self.hinges = [None]
        self.iv_state = [([[_ivq(x) for x in row] for row in I3], [iv.mpf(0)] * 3)]
        self.ex_state = [([[QF.of(x) for x in row] for row in I3], [QF()] * 3)]
        self._pts = [None]

    def depth(self):
        return len(self.faces) - 1

    # ------------------------------------------------------------------ hinges
    def _rotation(self, e, p, g, exact):
        """The rotation (Rot, t) about the hinge e shared by the faces p and g: R(x) = Rot x + t."""
        P = self.P
        u, v = P.edges[e]
        U, Vv = P.V[u], P.V[v]
        ev = sub(Vv, U)
        E2 = dot(ev, ev)
        np_, ng = P.normal[p], P.normal[g]
        cn = dot(np_, ng)
        sn = Fraction(dot(ev, cross(ng, np_)), 1) / E2
        if exact:
            inv = P.sqrtN[p] * P.sqrtN[g] * Fraction(1, P.N[p] * P.N[g])
            c = inv * cn
            S = inv * sn
            one = QF.of(1)
            conv = QF.of
        else:
            inv = 1 / (iv.sqrt(iv.mpf(P.N[p])) * iv.sqrt(iv.mpf(P.N[g])))
            c = inv * _ivq(cn)
            S = inv * _ivq(sn)
            one = iv.mpf(1)
            conv = _ivq
        ex = [[0, -ev[2], ev[1]], [ev[2], 0, -ev[0]], [-ev[1], ev[0], 0]]
        Rot = []
        for i in range(3):
            row = []
            for j in range(3):
                x = S * conv(ex[i][j]) + (one - c) * conv(ev[i] * ev[j] / E2)
                if i == j:
                    x = x + c
                row.append(x)
            Rot.append(row)
        Uc = [conv(x) for x in U]
        RU = _matvec(Rot, Uc)
        t = [Uc[i] - RU[i] for i in range(3)]
        return Rot, t

    def push(self, e, g):
        p = self.faces[-1]
        A, t = self.iv_state[-1]
        Rot, tr = self._rotation(e, p, g, exact=False)
        A2 = _matmul(A, Rot)
        At = _matvec(A, tr)
        t2 = [At[i] + t[i] for i in range(3)]
        self.faces.append(g)
        self.hinges.append(e)
        self.iv_state.append((A2, t2))
        self.ex_state.append(None)
        self._pts.append(None)

    def pop(self):
        self.faces.pop()
        self.hinges.pop()
        self.iv_state.pop()
        self.ex_state.pop()
        self._pts.pop()

    def _exact_state(self, j):
        if self.ex_state[j] is None:
            A, t = self._exact_state(j - 1)
            Rot, tr = self._rotation(self.hinges[j], self.faces[j - 1], self.faces[j], exact=True)
            A2 = _matmul(A, Rot)
            At = _matvec(A, tr)
            self.ex_state[j] = (A2, [At[i] + t[i] for i in range(3)])
        return self.ex_state[j]

    # ------------------------------------------------------------------ points
    def _coords_iv(self, j, x):
        A, t = self.iv_state[j]
        X = _matvec(A, [_ivq(c) for c in x])
        d = [X[i] + t[i] - _ivq(self.p0[i]) for i in range(3)]
        return (sum((self.ra_iv[i] * d[i] for i in range(3)), iv.mpf(0)),
                sum((self.rb_iv[i] * d[i] for i in range(3)), iv.mpf(0)))

    def _coords_exact(self, j, x):
        A, t = self._exact_state(j)
        X = _matvec(A, [QF.of(c) for c in x])
        d = [X[i] + t[i] - self.p0[i] for i in range(3)]
        al, be = QF(), QF()
        for i in range(3):
            al = al + d[i] * self.ra[i]
            be = be + d[i] * self.rb[i]
        return (al, be)

    def points(self, j):
        """The vertices of the face at depth j (vertex number -> Point)."""
        if self._pts[j] is None:
            f = self.faces[j]
            out = {}
            for v in self.P.faces[f]:
                x = self.P.V[v]
                if j == 0:
                    d = sub(x, self.p0)
                    al = sum((self.ra[i] * d[i] for i in range(3)), Fraction(0))
                    be = sum((self.rb[i] * d[i] for i in range(3)), Fraction(0))
                    exact = (QF.of(al), QF.of(be))
                    pt = Point((_ivq(al), _ivq(be)), (lambda ex=exact: ex), v, j)
                    pt._exact = exact
                else:
                    pt = Point(self._coords_iv(j, x), (lambda jj=j, xx=x: self._coords_exact(jj, xx)), v, j)
                out[v] = pt
            self._pts[j] = out
        return self._pts[j]

    def triangles(self, j):
        pts = self.points(j)
        return [(tri, [pts[v] for v in tri]) for tri in self.P.tris[self.faces[j]]]

    def to_3d(self, al, be):
        """The point in space with the coordinates (alpha, beta) in the plane of f_0."""
        return [self.p0[i] + al * self.a[i] + be * self.b[i] for i in range(3)]
