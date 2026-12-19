"""An evaluator that calls cpp/build/libufc.so (the evaluator in C++) with ctypes. The combinatorial structure comes from fasteval.Evaluator."""
import ctypes
import os
import numpy as np
from fasteval import Evaluator

from paths import LIBUFC

LIBUFC = os.environ.get("UFC_LIB", LIBUFC)        # another build of the library can be given with UFC_LIB

if not os.path.exists(LIBUFC):
    raise ImportError("the evaluator %s is missing: run make in search/cpp/" % LIBUFC)
_lib = ctypes.CDLL(LIBUFC)
_D = ctypes.POINTER(ctypes.c_double)
_I = ctypes.POINTER(ctypes.c_int)
_U = ctypes.POINTER(ctypes.c_ubyte)
_lib.evaluate.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, _D,
                          _I, _I, _I, _I,
                          ctypes.c_int, _I, _I,
                          ctypes.c_int, _I,
                          ctypes.c_int, _I, _I, _U,
                          ctypes.c_int, _I, _I, _I,
                          ctypes.c_double, ctypes.c_int,
                          _D, _D, _D, _D]
_lib.evaluate.restype = ctypes.c_int


def _p(a, t):
    return a.ctypes.data_as(t)


class CEvaluator:
    def __init__(self, faces, n):
        ev = Evaluator(faces, n)
        self.ev = ev
        self.faces, self.n, self.m, self.ne, self.T = ev.faces, n, ev.m, ev.ne, ev.T
        self.trees, self.edges = ev.trees, ev.edges
        self.fptr = np.cumsum([0] + [len(f) for f in ev.faces]).astype(np.int32)
        self.fidx = np.array([v for f in ev.faces for v in f], np.int32)
        self.edge_uv = np.array(ev.edges, np.int32).ravel()
        self.edge_f = np.array(ev.edge_faces, np.int32).ravel()
        self.order = ev.order.astype(np.int32).ravel()
        self.par = ev.par.astype(np.int32).ravel()
        self.tri_face = ev.tri_face.astype(np.int32)
        self.pI = ev.pI.astype(np.int32)
        self.pJ = ev.pJ.astype(np.int32)
        self.share = np.ascontiguousarray(ev.share.astype(np.uint8))
        # wedges (CSR)
        rows = ev.wedge_lists
        self.nw = len(rows)
        self.w_tree = ev.wedge_tree.astype(np.int32)
        ptr, cor = [0], []
        for r in rows:
            cor += sorted(r)
            ptr.append(len(cor))
        self.w_ptr = np.array(ptr, np.int32)
        self.w_corner = np.array(cor, np.int32)
        self.score = np.zeros(self.T)
        self.maxdep = np.zeros(self.T)
        self.curv = np.zeros(n)
        self.emb = np.zeros(1)

    def evaluate(self, V, tol=1e-9, embed=True):
        V = np.ascontiguousarray(V, dtype=float).ravel()
        rc = _lib.evaluate(self.n, self.m, self.ne, _p(V, _D),
                           _p(self.fptr, _I), _p(self.fidx, _I), _p(self.edge_uv, _I), _p(self.edge_f, _I),
                           self.T, _p(self.order, _I), _p(self.par, _I),
                           len(self.tri_face), _p(self.tri_face, _I),
                           len(self.pI), _p(self.pI, _I), _p(self.pJ, _I), _p(self.share, _U),
                           self.nw, _p(self.w_tree, _I), _p(self.w_ptr, _I), _p(self.w_corner, _I),
                           tol, 1 if embed else 0,
                           _p(self.score, _D), _p(self.emb, _D), _p(self.curv, _D), _p(self.maxdep, _D))
        return rc, self.score, self.emb[0], self.curv
