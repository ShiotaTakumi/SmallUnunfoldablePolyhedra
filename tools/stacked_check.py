#!/usr/bin/env python3
"""Check exactly whether a polyhedron with triangular faces is stacked (Python standard library only).

Usage: python3 tools/stacked_check.py [polyhedra/ATS11.json ...]     (default: ATS11)

A stacked polyhedron [DDE20, Section 4] is made from a tetrahedron by gluing tetrahedra to it, one at a
time, each to one triangular face of what is there, so that the two solids share nothing but that face.

What is checked, for integer or rational coordinates and with rational arithmetic only:
  1. Graph. Vertices of degree 3 are removed one after another (their three faces become one) until a
     tetrahedron is left. Each removed vertex and its three neighbours at that moment are one of the
     tetrahedra, and the one that is left is the last of them.
  2. Side. Every tetrahedron lies on the outer side of the face it is glued to (its volume, with the
     orientation of the faces, is positive).
  3. Every polyhedron on the way, from the tetrahedron to the whole, passes the exact checks of steps 1
     to 3 of check.py; in particular two of its faces meet only in the edges and vertices they share.
  4. As a cross-check, no two tetrahedra have intersecting interiors (separating planes), and their
     volumes add up to the volume of the polyhedron.
Steps 1 to 3 are the definition: let the polyhedron R be made from P by gluing the tetrahedron T to the
face f. A point that P and T share outside f would lie on a face of P other than f and on a face of T
other than f. Both are faces of R, so by step 3 the point lies on an edge or a vertex that they share,
and these lie on f, a contradiction. The exit status is 0 if every given polyhedron is stacked.
"""
import os
import sys
from itertools import combinations

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import check as C  # noqa: E402


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def det3(a, b, c):
    return dot(cross(a, b), c)


def reduce_to_tetra(n, faces):
    """Remove vertices of degree 3 until a tetrahedron is left. Returns (the tetrahedra, the faces left),
    or (None, the faces left) if this stops earlier. A tetrahedron is (v, a, b, c): the faces (v, a, b),
    (v, b, c), (v, c, a) point outwards, and the face (a, b, c) is left when v is removed. The last
    tetrahedron is written in the same way."""
    F = [tuple(f) for f in faces]
    alive = set(range(n))
    tets = []
    while len(alive) > 4:
        inc = {v: [f for f in F if v in f] for v in alive}
        cand = [v for v in sorted(alive) if len(inc[v]) == 3]
        if not cand:
            return None, F
        v = cand[0]
        nxt = {}
        for f in inc[v]:
            i = f.index(v)
            nxt[f[(i + 1) % 3]] = f[(i + 2) % 3]
        a = min(nxt)
        b = nxt[a]
        c = nxt[b]
        if nxt.get(c) != a or len({a, b, c}) != 3:
            return None, F
        tets.append((v, a, b, c))
        F = [f for f in F if v not in f] + [(a, b, c)]
        alive.discard(v)
    if len(F) != 4:
        return None, F
    a, b, c = F[0]
    d = (alive - {a, b, c}).pop()
    tets.append((d, a, c, b))        # (a, b, c) points outwards and d is behind it
    return tets, F


def volume6(V, tet):
    """Six times the volume of a tetrahedron (v, a, b, c), positive if v is outside the face (a, b, c)."""
    v, a, b, c = tet
    return -det3(sub(V[a], V[v]), sub(V[b], V[v]), sub(V[c], V[v]))


def interiors_disjoint(P, Q):
    """Whether the interiors of two tetrahedra (four points each) are disjoint: whether one of the normals of
    the faces and the cross products of the edges separates them."""
    axes = [cross(sub(T[j], T[i]), sub(T[k], T[i])) for T in (P, Q) for i, j, k in combinations(range(4), 3)]
    eP = [sub(P[j], P[i]) for i, j in combinations(range(4), 2)]
    eQ = [sub(Q[j], Q[i]) for i, j in combinations(range(4), 2)]
    axes += [cross(u, w) for u in eP for w in eQ]
    for ax in axes:
        if ax == (0, 0, 0):
            continue
        p = [dot(ax, x) for x in P]
        q = [dot(ax, x) for x in Q]
        if max(p) <= min(q) or max(q) <= min(p):
            return True
    return False


def stages(n, faces):
    """The faces of the polyhedra on the way, from the whole down to the tetrahedron, in the order in which
    reduce_to_tetra removes the vertices."""
    tets, _ = reduce_to_tetra(n, faces)
    F, out = [tuple(f) for f in faces], [[tuple(f) for f in faces]]
    for v, a, b, c in tets[:-1]:
        F = [f for f in F if v not in f] + [(a, b, c)]
        out.append(F)
    return out


def embedded(V, faces):
    """None if the surface passes the exact checks of steps 1 to 3 of check.py, or else the reason why not."""
    used = sorted({v for f in faces for v in f})
    ix = {v: i for i, v in enumerate(used)}
    try:
        P = C.Polyhedron({"name": "part", "vertices": [[str(x) for x in V[v]] for v in used],
                          "faces": [[ix[v] for v in f] for f in faces]})
        C.check_combinatorics(P)
        C.check_faces(P)
        C.check_embedding(P)
    except C.CheckFailed as e:
        return str(e)
    return None


def analyse(V, faces):
    """A dictionary: tetrahedra (None if the graph is not that of a stacked polyhedron), stuck (the number of
    faces at which the removal of vertices stops), volumes6, total6, failed (the polyhedra on the way that
    fail, with the reason), crossing (the pairs of tetrahedra whose interiors meet), stacked."""
    res = {"tetrahedra": None, "stacked": False}
    if any(len(f) != 3 for f in faces):
        res["stuck"] = len(faces)
        return res
    tets, rest = reduce_to_tetra(len(V), faces)
    res["stuck"] = len(rest)
    if tets is None:
        return res
    solid = [[V[k] for k in t] for t in tets]
    res["tetrahedra"] = tets
    res["volumes6"] = [volume6(V, t) for t in tets]
    res["total6"] = sum(det3(V[a], V[b], V[c]) for a, b, c in faces)
    res["failed"] = [(len(F), why) for F, why in ((F, embedded(V, F)) for F in stages(len(V), faces)) if why]
    res["crossing"] = [(i, j) for i, j in combinations(range(len(tets)), 2) if not interiors_disjoint(solid[i], solid[j])]
    res["stacked"] = min(res["volumes6"]) > 0 and not res["failed"]
    if res["stacked"]:
        assert sum(res["volumes6"]) == res["total6"] and not res["crossing"], "the cross-check failed"
    return res


def main():
    good = True
    for path in sys.argv[1:] or [os.path.join(ROOT, "polyhedra", "ATS11.json")]:
        P = C.Polyhedron.load(path)
        r = analyse(P.V, P.F)
        print("%s: %d vertices, %d faces" % (P.name, len(P.V), len(P.F)))
        if r["tetrahedra"] is None:
            print("  the graph is not that of a stacked polyhedron: removing vertices of degree 3 stops at %d faces" % r["stuck"])
        else:
            k = len(r["tetrahedra"])
            for t, v in zip(r["tetrahedra"], r["volumes6"]):
                print("  tetrahedron %s: 6 x volume = %s%s" % ("".join(P.vname(x) for x in t), v, "" if v > 0 else "  (wrong side)"))
            print("  polyhedra on the way that pass steps 1 to 3 of check.py: %d of %d" % (k - len(r["failed"]), k))
            for nf, why in r["failed"]:
                print("    with %d faces: %s" % (nf, why))
            print("  cross-check: 6 x volume of the polyhedron = %s, sum over the tetrahedra = %s; pairs of tetrahedra "
                  "whose interiors meet: %d of %d" % (r["total6"], sum(r["volumes6"]), len(r["crossing"]), k * (k - 1) // 2))
        print("  RESULT  %s is %sstacked." % (P.name, "" if r["stacked"] else "not "))
        good &= r["stacked"]
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
