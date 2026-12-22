"""How far a shape is from being stacked (made from a tetrahedron by gluing tetrahedra to its faces, one at a time). Used by the search for ATS11 in python/negcurv/run.py.

The graph alone gives the tetrahedra (reduce_to_tetra of tools/stacked_check.py). For a shape V, the measure is the sum of
  - over the tetrahedra, max(0, hmin - h), where h is the least height (3 x volume / the area of the largest face; negative if the tetrahedron points inwards) / the diameter of V;
  - over the pairs of tetrahedra, max(0, p - 1e-9), where p is the depth to which they enter each other (separating axes) / the diameter of V.
If it is 0, the shape is stacked in floating point; this is not a proof. The exact check is tools/stacked_check.py.
"""
import os
import sys
from itertools import combinations

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from paths import REPO  # noqa: E402
sys.path.insert(0, os.path.join(REPO, "tools"))
from stacked_check import reduce_to_tetra  # noqa: E402

FACE_IDX = np.array(list(combinations(range(4), 3)))       # the 4 faces of a tetrahedron
EDGE_IDX = np.array(list(combinations(range(4), 2)))       # its 6 edges


class Stack:
    """Finds the tetrahedra from the graph (the faces), and measures how far a shape V is from being stacked."""

    def __init__(self, n, faces):
        tets, _ = reduce_to_tetra(n, [tuple(int(v) for v in f) for f in faces])
        assert tets is not None, "the graph is not that of a stacked polyhedron"
        self.F = np.array(faces, int)
        self.T = np.array(tets, int)                        # (m, 4): (v, a, b, c)
        self.pairs = np.array(list(combinations(range(len(tets)), 2)))

    def measure(self, V, hmin):
        """(the measure, the least height / diameter, the greatest depth / diameter)."""
        L = float(np.sqrt(((V[:, None, :] - V[None, :, :]) ** 2).sum(-1)).max())
        F = self.F
        sign = np.sign(np.einsum("ij,ij->", V[F[:, 0]], np.cross(V[F[:, 1]], V[F[:, 2]])))   # the orientation of the faces (positive if outwards)
        P = V[self.T]                                       # (m, 4, 3)
        vol = -sign * np.einsum("ij,ij->i", np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]), P[:, 3] - P[:, 0]) / 6.0
        nrm = np.cross(P[:, FACE_IDX[:, 1]] - P[:, FACE_IDX[:, 0]], P[:, FACE_IDX[:, 2]] - P[:, FACE_IDX[:, 0]])   # (m, 4, 3)
        area = 0.5 * np.sqrt((nrm ** 2).sum(-1)).max(1)
        h = 3.0 * vol / np.maximum(area, 1e-300) / L
        edg = P[:, EDGE_IDX[:, 1]] - P[:, EDGE_IDX[:, 0]]   # (m, 6, 3)
        i, j = self.pairs[:, 0], self.pairs[:, 1]
        ax = np.concatenate([nrm[i], nrm[j], np.cross(edg[i][:, :, None, :], edg[j][:, None, :, :]).reshape(len(i), 36, 3)], 1)
        ln = np.sqrt((ax ** 2).sum(-1))                     # (p, 44)
        ok = ln > 1e-12 * L * L
        ax = ax / np.where(ok, ln, 1.0)[..., None]
        pi = np.einsum("pak,pvk->pav", ax, P[i])
        pj = np.einsum("pak,pvk->pav", ax, P[j])
        ov = np.minimum(pi.max(-1), pj.max(-1)) - np.maximum(pi.min(-1), pj.min(-1))
        pen = np.where(ok, ov, np.inf).min(1) / L           # the depth of each pair (at most 0: the interiors are disjoint)
        sv = float(np.maximum(0.0, hmin - h).sum() + np.maximum(0.0, pen - 1e-9).sum())
        return sv, float(h.min()), float(pen.max())
