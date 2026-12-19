"""Count and list the spanning trees all of whose leaves are spikes (vertices of P): the LR trees. The core is in C++ (cpp/src/lr_count.cpp; make in search/cpp/).

In a shape where every vertex other than the spikes has negative curvature, the edge unfoldings without overlap are LR trees (a leaf of negative curvature gives an overlap).
Used to see whether, for 11 to 19 vertices where not all spanning trees can be listed, the LR trees alone can be checked.

Usage (as a module):
  lrcount(faces, n, P) -> int                 the number of LR trees (counted by walking through them)
  lrtrees(faces, n, P) -> (E, trees)          list all LR trees. E is the list of edges (u, v);
                                              trees is uint8 of shape (number, n-1), holding indices into E
  lrcount_exact(faces, n, P) -> int           the number of LR trees (without walking, by determinants and inclusion-exclusion; independent of lrcount)
"""
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from paths import CPP_BUILD  # noqa: E402

LRCOUNT = os.path.join(CPP_BUILD, "lr_count")


def edges_of(F):
    return sorted({(min(f[i], f[(i + 1) % 3]), max(f[i], f[(i + 1) % 3])) for f in F for i in range(3)})


def bfs_order(E, n):
    """Order the edges by breadth-first search from vertex 0 (so that pruning starts early)."""
    adj = {v: [] for v in range(n)}
    for i, (a, b) in enumerate(E):
        adj[a].append(i)
        adj[b].append(i)
    seen, order, q, used = {0}, [], [0], set()
    while q:
        v = q.pop(0)
        for i in adj[v]:
            if i not in used:
                used.add(i)
                order.append(i)
            a, b = E[i]
            w = b if a == v else a
            if w not in seen:
                seen.add(w)
                q.append(w)
    return [E[i] for i in order]


def _input(E, n, P, cap):
    return (f"{n} {len(E)}\n" + "\n".join(f"{a} {b}" for a, b in E)
            + f"\n{len(P)} " + " ".join(map(str, P)) + f"\n{cap}\n")


def lrcount(F, n, P, cap=10**12):
    E = bfs_order(edges_of(F), n)
    return int(subprocess.run([LRCOUNT], input=_input(E, n, P, cap), capture_output=True, text=True, check=True).stdout)


def lrtrees(F, n, P, cap=10**8, text=False):
    """List all LR trees (stopping at cap). With text=True it reads lr_count list (one tree per line); by default lr_count bin."""
    E = bfs_order(edges_of(F), n)
    s = _input(E, n, P, cap)
    if text:
        out = subprocess.run([LRCOUNT, "list"], input=s, capture_output=True, text=True, check=True).stdout
        rows = [list(map(int, line.split())) for line in out.splitlines()]
        return E, np.array(rows, np.uint8).reshape(-1, n - 1)
    out = subprocess.run([LRCOUNT, "bin"], input=s.encode(), capture_output=True, check=True).stdout
    return E, np.frombuffer(out, np.uint8).reshape(-1, n - 1)


def lrcount_exact(F, n, P):
    """The number of LR trees, without walking through them (an exact integer).

    Let N be the vertices other than those of P. By inclusion-exclusion,
      (spanning trees in which no vertex of N is a leaf) = sum over A in N of (-1)^|A| (spanning trees in which every vertex of A is a leaf).
    With 3 or more vertices two leaves are never adjacent, so a spanning tree in which every vertex of A is a leaf is
    a spanning tree of the graph without A, with each vertex of A joined to one of its neighbours outside A. Their number is
      tau(G - A) * prod over a in A of (the number of neighbours of a outside A).
    tau is the matrix-tree theorem (a minor of the Laplacian). The determinant is computed in floating point and rounded to an integer (it stops if
    the value before rounding is 0.01 or more from an integer). The sum is in Python integers. Not for shapes with |N| above 20.
    """
    E = edges_of(F)
    P = sorted(set(P))
    N = [v for v in range(n) if v not in P]
    assert P and n >= 3 and len(N) <= 20
    Adj = np.zeros((n, n))
    for a, b in E:
        Adj[a, b] = Adj[b, a] = 1
    root = P[0]
    keep = [v for v in range(n) if v != root]
    total = 0
    k = len(N)
    for lo in range(0, 1 << k, 1 << 14):
        masks = np.arange(lo, min(lo + (1 << 14), 1 << k))
        inA = np.zeros((len(masks), n), bool)
        for i, v in enumerate(N):
            inA[:, v] = (masks >> i) & 1
        out = ~inA                                              # (B, n) outside A
        A2 = Adj[None] * out[:, :, None] * out[:, None, :]      # the adjacency matrix of G - A
        L = -A2
        d = A2.sum(2)
        idx = np.arange(n)
        L[:, idx, idx] = np.where(out, d, 1.0)                  # the rows and columns of the removed vertices become the identity (the determinant does not change)
        det = np.linalg.det(L[:, keep][:, :, keep])
        tau = np.rint(det)
        if np.abs(det - tau).max() > 0.01:
            raise ArithmeticError("a determinant is not close to an integer")
        nbout = (Adj[None] * out[:, None, :]).sum(2)            # (B, n) the number of neighbours outside A
        for b in range(len(masks)):
            t = int(tau[b])
            if t == 0:
                continue
            for v in np.nonzero(inA[b])[0]:
                t *= int(nbout[b, v])
            total += -t if bin(int(masks[b])).count("1") & 1 else t
    return total
