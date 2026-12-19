"""Whether the two end faces of a path partial unfolding overlap, decided exactly.

Split into triangles, two faces have intersecting interiors if and only if some pair of their
triangles has intersecting interiors (the interiors are open, so an intersection has positive area
and contains points off the boundaries of the triangles, which have measure zero).
Two triangles have disjoint interiors if and only if a line through an edge of one of them separates
them, touching on the boundary allowed (the separating axis theorem for convex polygons: the edge
directions of their Minkowski difference are those of the edges of the two triangles). This test
uses only signs of orientations (orient_sign, exact).

When they overlap, a witness is made: a rational point strictly inside both triangles. It is
verified by checking that the six orientations of the point with respect to the edges of the two
triangles are positive.
"""
from fractions import Fraction

import mpmath
from mpmath import iv

from .field import QF
from .unfolding import Point, orient_sign


def separating_axis(TA, TB):
    """An edge that separates the triangles TA and TB (triples of Points, counterclockwise),
    or None if their interiors intersect."""
    for tag, T, O in (("a", TA, TB), ("b", TB, TA)):
        for i in range(3):
            p, q, r = T[i], T[(i + 1) % 3], T[(i + 2) % 3]
            s = orient_sign(p, q, r)
            if s == 0:
                raise ValueError("degenerate triangle")
            if all(s * orient_sign(p, q, x) <= 0 for x in O):
                return (tag, i)
    return None


def _clip(poly, a, b):
    """The part of the polygon poly on the left of the directed line a -> b, closed (mpmath floating point)."""
    out = []
    k = len(poly)
    for i in range(k):
        p, q = poly[i], poly[(i + 1) % k]
        sp = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
        sq = (b[0] - a[0]) * (q[1] - a[1]) - (b[1] - a[1]) * (q[0] - a[0])
        if sp >= 0:
            out.append(p)
        if (sp >= 0) != (sq >= 0):
            t = sp / (sp - sq)
            out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    return out


def witness(TA, TB):
    """A rational point (alpha, beta) strictly inside both TA and TB, or None if none is found.
    Floating point only proposes the point; it is accepted only after the exact check."""
    with mpmath.workdps(60):
        A = [(mpmath.mpf(x.iv[0].mid), mpmath.mpf(x.iv[1].mid)) for x in TA]
        B = [(mpmath.mpf(x.iv[0].mid), mpmath.mpf(x.iv[1].mid)) for x in TB]
        poly = list(A)
        for i in range(3):
            poly = _clip(poly, B[i], B[(i + 1) % 3])
            if not poly:
                return None
        cx = sum(p[0] for p in poly) / len(poly)
        cy = sum(p[1] for p in poly) / len(poly)
        sx, sy = mpmath.nstr(cx, 50), mpmath.nstr(cy, 50)
    for digits in (4, 8, 12, 16, 24, 32, 45):
        al = Fraction(sx).limit_denominator(10 ** digits)
        be = Fraction(sy).limit_denominator(10 ** digits)
        ex = (QF.of(al), QF.of(be))
        w = Point((iv.mpf(al.numerator) / al.denominator, iv.mpf(be.numerator) / be.denominator),
                  (lambda e=ex: e), None, None)
        w._exact = ex
        if all(orient_sign(T[i], T[(i + 1) % 3], w) > 0 for T in (TA, TB) for i in range(3)):
            return al, be
    return None


class PairJudgement:
    def __init__(self, overlap, tri_a=None, tri_b=None, point=None):
        self.overlap = overlap          # True: the interiors intersect; False: they do not
        self.tri_a = tri_a              # the two triangles that overlap (vertex numbers)
        self.tri_b = tri_b
        self.point = point              # the witness (alpha, beta)


def judge_end(unf, want_witness=True):
    """Decide whether the first face (depth 0) and the last face of a PathUnfolder overlap."""
    k = unf.depth()
    A = unf.triangles(0)
    B = unf.triangles(k)
    for ta, TA in A:
        for tb, TB in B:
            if separating_axis(TA, TB) is None:
                pt = witness(TA, TB) if want_witness else None
                if want_witness and pt is None:
                    raise RuntimeError("overlap proven but no witness point found")
                return PairJudgement(True, ta, tb, pt)
    return PairJudgement(False)
