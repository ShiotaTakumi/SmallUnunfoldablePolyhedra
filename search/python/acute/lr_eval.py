"""An evaluator that measures the overlap of edge unfoldings for the LR trees only (the spanning trees all of whose leaves are spikes). The core is in C++ (cpp/src/lr_eval.cpp; make in search/cpp/).

In a shape where every vertex other than the spikes has negative curvature, the edge unfoldings without overlap are LR trees, so checking the LR trees is enough
(this evaluator does not look at whether the curvature is negative; the caller checks that). The measure of overlap and the score are those of cpp/src/evaluator.cpp.
The test of the embedding in 3 dimensions is called separately with embed. Measured in floating point only; this is not a proof.

Usage (as a module):
  ev = LREvaluator(faces, n, P)        lists and keeps the LR trees (ev.trees, ev.E)
  ev.evaluate(V) -> a score per tree   positive: the depth of the overlap; at most 0: minus the margin to an overlap
  ev.embed(V) -> (rc, margin, curvature)   the margin of the embedding in 3 dimensions and the curvatures of the vertices (the test of cpp/src/evaluator.cpp itself)
  ev.count(V) -> int                   only the number of trees without overlap (fast: a tree stops at its first overlap)
"""
import ctypes
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from lr_count import lrtrees  # noqa: E402
from paths import LIBLR, LIBUFC_LR  # noqa: E402
from unfold import orient_faces  # noqa: E402

if not os.path.exists(LIBLR):
    raise ImportError("the evaluator %s is missing: run make in search/cpp/" % LIBLR)
_lib = ctypes.CDLL(LIBLR)
_D = ctypes.POINTER(ctypes.c_double)
_I = ctypes.POINTER(ctypes.c_int)
_U = ctypes.POINTER(ctypes.c_ubyte)
_lib.lr_evaluate.argtypes = [ctypes.c_int, ctypes.c_int, _D, _I, ctypes.c_int, _I,
                             ctypes.c_longlong, _U, ctypes.c_double, ctypes.c_int, ctypes.c_double, _D]
_lib.lr_evaluate.restype = ctypes.c_longlong

# the test of the embedding and the curvatures come from evaluate of evaluator.cpp called with 0 spanning trees (the build with larger limits on vertices and faces)
if not os.path.exists(LIBUFC_LR):
    raise ImportError("the evaluator %s is missing: run make in search/cpp/" % LIBUFC_LR)
_ufc = ctypes.CDLL(LIBUFC_LR)
_ufc.evaluate.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, _D, _I, _I, _I, _I,
                          ctypes.c_int, _I, _I, ctypes.c_int, _I, ctypes.c_int, _I, _I, _U,
                          ctypes.c_int, _I, _I, _I, ctypes.c_double, ctypes.c_int, _D, _D, _D, _D]
_ufc.evaluate.restype = ctypes.c_int


class LREvaluator:
    def __init__(self, faces, n, P, cap=10**8, threads=1):
        self.n, self.P, self.threads = n, list(P), threads
        self.F = np.ascontiguousarray(orient_faces(faces), np.int32)
        self.m = len(self.F)
        self.E, trees = lrtrees(faces, n, P, cap)
        self.trees = np.ascontiguousarray(trees)
        self.T = len(self.trees)
        self.capped = self.T >= cap                 # True: cut off at cap, so not all LR trees
        self.edge_uv = np.ascontiguousarray(np.array(self.E, np.int32).ravel())
        self.score = np.zeros(self.T)
        # the form passed to evaluator.cpp: the offsets of the faces, the edges (u < v) and the faces on their two sides (first the face with the edge in the direction u->v)
        own = {(int(f[k]), int(f[(k + 1) % 3])): i for i, f in enumerate(self.F) for k in range(3)}
        self._edges = sorted((a, b) for (a, b) in own if a < b)
        self._euv = np.ascontiguousarray(np.array(self._edges, np.int32).ravel())
        self._ef = np.ascontiguousarray(np.array([(own[(a, b)], own[(b, a)]) for a, b in self._edges], np.int32).ravel())
        self._fptr = np.arange(0, 3 * self.m + 1, 3, dtype=np.int32)
        self._tri_face = np.arange(self.m, dtype=np.int32)
        self._zi = np.zeros(4, np.int32)
        self._zu = np.zeros(4, np.uint8)
        self._emb = np.zeros(1)
        self._curv = np.zeros(n)
        self._sc = np.zeros(4)

    def _call(self, V, tol, score, stop=0.0):
        V = np.ascontiguousarray(V, dtype=float).ravel()
        r = _lib.lr_evaluate(self.n, self.m, V.ctypes.data_as(_D), self.F.ctypes.data_as(_I),
                             len(self.E), self.edge_uv.ctypes.data_as(_I),
                             self.T, self.trees.ctypes.data_as(_U), tol, self.threads, stop, score)
        if r < 0:
            raise ValueError("the input of lr_evaluate is wrong (orientation of the faces, or the limits on sizes)")
        return int(r)

    def evaluate(self, V, tol=1e-9, stop=0.0):
        """With stop > 0, a tree stops at the first pair deeper than stop (its score is that depth)."""
        self.nonover = self._call(V, tol, self.score.ctypes.data_as(_D), stop)
        return self.score

    def embed(self, V):
        """(rc, margin of the embedding, curvatures of the vertices). If rc is not 0 or the margin is negative, it is not an embedding."""
        V = np.ascontiguousarray(V, dtype=float).ravel()
        zi, zu = self._zi.ctypes.data_as(_I), self._zu.ctypes.data_as(_U)
        rc = _ufc.evaluate(self.n, self.m, len(self._edges), V.ctypes.data_as(_D),
                           self._fptr.ctypes.data_as(_I), self.F.ctypes.data_as(_I),
                           self._euv.ctypes.data_as(_I), self._ef.ctypes.data_as(_I),
                           0, zi, zi, self.m, self._tri_face.ctypes.data_as(_I), 0, zi, zi, zu,
                           0, zi, zi, zi, 1e-9, 1,
                           self._sc.ctypes.data_as(_D), self._emb.ctypes.data_as(_D), self._curv.ctypes.data_as(_D), None)
        return rc, float(self._emb[0]), self._curv

    def count(self, V, tol=1e-9):
        return self._call(V, tol, None)
