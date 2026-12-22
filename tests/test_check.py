"""Tests of check.py: the polyhedra of polyhedra/, control polyhedra that do unfold, and invalid inputs.

Run with `make test` or `python3 -m unittest discover -s tests -v`.
"""
import math
import os
import sys
import unittest
from fractions import Fraction

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))

import check as C  # noqa: E402
import stacked_check as S  # noqa: E402


def analyse(vertices, faces, name="test"):
    P = C.Polyhedron({"name": name, "vertices": vertices, "faces": faces})
    return P, C.analyse(P)


TETRAHEDRON = ([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
               [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])

CUBE = ([[0, 0, 0], [0, 0, 1], [0, 1, 0], [0, 1, 1], [1, 0, 0], [1, 0, 1], [1, 1, 0], [1, 1, 1]],
        [[0, 2, 6, 4], [1, 5, 7, 3], [0, 4, 5, 1], [2, 3, 7, 6], [0, 1, 3, 2], [4, 6, 7, 5]])

OCTAHEDRON_FACES = [[4, 0, 2], [4, 2, 1], [4, 1, 3], [4, 3, 0], [5, 2, 0], [5, 1, 2], [5, 3, 1], [5, 0, 3]]
OCTAHEDRON = ([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], OCTAHEDRON_FACES)

Q_VERTICES = [[7, 4, 0], [-6, -3, 0], [3, 1, 0], [0, 0, 0], [3, 2, 1]]
Q_FACES = [[3, 2, 1, 0], [4, 0, 1], [4, 1, 2], [4, 2, 3], [4, 3, 0]]


class ThePolyhedra(unittest.TestCase):
    # name: (vertices, edges, faces, spanning trees, vertices of negative curvature)
    EXPECTED = {
        "Q": (5, 8, 5, 45, ["d", "p"]),
        "CF7": (7, 13, 8, 585, ["d", "f", "g"]),
        "T7": (7, 15, 10, 1488, ["a", "f", "g"]),
    }

    def test_every_edge_unfolding_overlaps(self):
        for name, (nv, ne, nf, trees, negative) in self.EXPECTED.items():
            with self.subTest(name=name):
                P = C.Polyhedron.load(os.path.join(ROOT, "polyhedra", name + ".json"))
                res = C.analyse(P)
                self.assertEqual((len(P.V), len(P.edges), len(P.F)), (nv, ne, nf))
                self.assertEqual(res["trees"], trees)
                self.assertEqual(res["overlapping"], trees)
                self.assertEqual([P.vname(v) for v, c in enumerate(P.curvature) if c == "negative"], negative)
                self.assertNotIn("undecided", P.curvature)
                self.assertTrue(P.forests_excluded)

    # Their edge unfoldings are checked by `make check`, not here (it takes minutes).
    EXPECTED_ACUTE = {
        "AT10": (10, 24, 16, 131976, ["c", "d", "f", "h", "i", "j"]),
        "ATS11": (11, 27, 18, 495360, ["a", "b", "c", "d", "e", "f", "g"]),
    }

    def test_AT10_and_ATS11_without_their_edge_unfoldings(self):
        for name, expected in self.EXPECTED_ACUTE.items():
            with self.subTest(name=name):
                self.check_acute(name, *expected)

    def check_acute(self, name, nv, ne, nf, trees, negative):
        P = C.Polyhedron.load(os.path.join(ROOT, "polyhedra", name + ".json"))
        C.check_combinatorics(P)
        C.check_faces(P)
        C.check_embedding(P)
        C.angle_sums(P)
        self.assertEqual((len(P.V), len(P.edges), len(P.F)), (nv, ne, nf))
        self.assertEqual(C.count_spanning_trees(len(P.F), P.dual), trees)
        self.assertEqual([P.vname(v) for v, c in enumerate(P.curvature) if c == "negative"], negative)
        self.assertNotIn("undecided", P.curvature)
        # every face angle is acute: the dot product of the two edges at the corner is positive (exact)
        for f in P.F:
            self.assertEqual(len(f), 3)
            for i in range(3):
                a, b, c = (P.V[f[(i + k) % 3]] for k in range(3))
                self.assertGreater(C.vdot(C.vsub(a, b), C.vsub(c, b)), 0)

    def test_face_kinds(self):
        kinds = {"Q": (False, False), "CF7": (True, False), "T7": (True, True), "AT10": (True, True),
                 "ATS11": (True, True)}
        for name, (all_convex, all_triangles) in kinds.items():
            with self.subTest(name=name):
                P = C.Polyhedron.load(os.path.join(ROOT, "polyhedra", name + ".json"))
                C.check_combinatorics(P)
                C.check_faces(P)
                self.assertEqual(all(P.convex), all_convex)
                self.assertEqual(all(len(f) == 3 for f in P.F), all_triangles)


class Stacked(unittest.TestCase):
    """tools/stacked_check.py: ATS11 is stacked; polyhedra that are not are recognized."""

    def test_ATS11_is_stacked(self):
        P = C.Polyhedron.load(os.path.join(ROOT, "polyhedra", "ATS11.json"))
        r = S.analyse(P.V, P.F)
        self.assertTrue(r["stacked"])
        self.assertEqual(len(r["tetrahedra"]), 8)
        self.assertEqual((r["failed"], r["crossing"]), ([], []))

    def test_graphs_that_are_not_stacked(self):
        AT10 = C.Polyhedron.load(os.path.join(ROOT, "polyhedra", "AT10.json"))
        for name, (V, F, stuck) in {"AT10": (AT10.V, AT10.F, 8), "octahedron": OCTAHEDRON + (8,), "cube": CUBE + (6,)}.items():
            with self.subTest(name=name):
                r = S.analyse(V, F)
                self.assertEqual((r["stacked"], r["tetrahedra"], r["stuck"]), (False, None, stuck))

    def test_a_dent_is_not_stacked(self):
        # A tetrahedron with a vertex above one face is stacked; with the vertex pushed in, it is not.
        V, F = TETRAHEDRON
        faces = F[:3] + [[1, 2, 4], [2, 3, 4], [3, 1, 4]]
        self.assertTrue(S.analyse(V + [[1, 1, 1]], faces)["stacked"])
        inside = ["1/5", "1/5", "1/5"]
        P = C.Polyhedron({"vertices": V + [inside], "faces": faces})
        r = S.analyse(P.V, P.F)
        self.assertFalse(r["stacked"])
        self.assertLess(min(r["volumes6"]), 0)


class Controls(unittest.TestCase):
    """Polyhedra that have non-overlapping edge unfoldings: the checker must not report overlap."""

    def test_platonic_solids_do_not_overlap(self):
        for name, (V, F, trees) in {"tetrahedron": TETRAHEDRON + (16,), "cube": CUBE + (384,),
                                    "octahedron": OCTAHEDRON + (384,)}.items():
            with self.subTest(name=name):
                P, res = analyse(V, F, name)
                self.assertEqual(res["trees"], trees)
                self.assertEqual(res["overlapping"], 0)
                self.assertEqual(set(P.curvature), {"positive"})

    def test_q_with_a_higher_apex_overlaps_only_sometimes(self):
        P, res = analyse(Q_VERTICES[:4] + [[3, 2, 3]], Q_FACES, "Q with apex at height 3")
        self.assertEqual(res["trees"], 45)
        self.assertGreater(res["overlapping"], 0)
        self.assertLess(res["overlapping"], 45)


class InvalidInputs(unittest.TestCase):
    def assertRejected(self, vertices, faces, message):
        with self.assertRaises(C.CheckFailed) as cm:
            analyse(vertices, faces)
        self.assertIn(message, str(cm.exception))

    def test_faces_listed_clockwise(self):
        self.assertRejected(Q_VERTICES, [f[::-1] for f in Q_FACES], "signed volume")

    def test_apex_below_the_base(self):
        self.assertRejected(Q_VERTICES[:4] + [[3, 2, -1]], Q_FACES, "signed volume")

    def test_non_planar_face(self):
        self.assertRejected([[7, 4, 1]] + Q_VERTICES[1:], Q_FACES, "not planar")

    def test_self_intersecting_octahedron(self):
        V = [[-3, 1, -4], [-4, -4, 4], [-4, 2, -1], [2, -4, 4], [-1, 3, 3], [4, -1, 1]]
        self.assertRejected(V, OCTAHEDRON_FACES, "meet outside")

    def test_graph_not_3_connected(self):
        # Four quadrilaterals N-x-S-y around a sphere: removing N and S disconnects the graph.
        V = [[0, 0, 2], [0, 0, -2], [1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]]
        F = [[0, 2, 1, 3], [0, 3, 1, 4], [0, 4, 1, 5], [0, 5, 1, 2]]
        self.assertRejected(V, F, "3-connected")

    def test_open_surface(self):
        V, F = TETRAHEDRON
        self.assertRejected(V + [[1, 1, 1]], F[:3] + [[1, 2, 4], [1, 4, 3]], "lies on only one face")

    def test_straight_angle(self):
        V = [[0, 0, 0], [2, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
        self.assertRejected(V, [[0, 3, 1, 2], [0, 2, 4], [2, 1, 4], [1, 3, 4], [3, 0, 4]], "straight angle")

    def test_floating_point_coordinates(self):
        with self.assertRaises(C.CheckFailed):
            C.Polyhedron({"vertices": [[0.5, 0, 0]], "faces": []})


def contains(iv, x, tol):
    """Whether the interval iv meets [x - tol, x + tol] (x and tol are Fractions)."""
    return Fraction(iv.lo, C.ONE) <= x + tol and x - tol <= Fraction(iv.hi, C.ONE)


# The first 60 decimal digits of pi: the true value lies within 10^-59 of this.
PI_60 = Fraction("3.14159265358979323846264338327950288419716939937510582097494")


class Arithmetic(unittest.TestCase):
    def test_pi(self):
        self.assertTrue(contains(C.PI, PI_60, Fraction(1, 10 ** 59)))
        self.assertLess(C.PI.width(), 1e-40)

    def test_sqrt(self):
        r = C.I.of(2).sqrt()
        self.assertTrue(Fraction(r.lo, C.ONE) ** 2 <= 2 <= Fraction(r.hi, C.ONE) ** 2)

    def test_atan(self):
        for x in (Fraction(-7, 3), Fraction(1, 7), Fraction(40)):
            a = C.atan_I(C.I.of(x))
            self.assertTrue(contains(a, Fraction(math.atan(x)), Fraction(1, 10 ** 14)))
            self.assertLess(a.width(), 1e-40)
        # arctan(1) = pi / 4, compared at full precision.
        self.assertTrue(contains(C.atan_I(C.I.of(1)) * 4, PI_60, Fraction(1, 10 ** 40)))

    def test_right_angle(self):
        self.assertTrue(contains(C.face_angle_I(0, 1, 1) * 2, PI_60, Fraction(1, 10 ** 40)))

    def test_matrix_tree_theorem(self):
        # K4 (the dual graph of the tetrahedron) has 16 spanning trees.
        dual = [(f, g, None) for f in range(4) for g in range(f + 1, 4)]
        self.assertEqual(C.count_spanning_trees(4, dual), 16)
        self.assertEqual(len(C.spanning_trees(4, dual)), 16)


if __name__ == "__main__":
    unittest.main()
