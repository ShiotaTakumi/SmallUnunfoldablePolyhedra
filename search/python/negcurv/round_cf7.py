"""Round a shape of CF7 from run.py all of whose edge unfoldings overlap (J = 0) to small integer coordinates, keeping its two quadrilaterals planar.

Turn it so that the first quadrilateral is horizontal (at random about the z-axis), and round with the same integer z for its 4 vertices.
For the second quadrilateral, move one of its vertices that is not on the first one by at most 2 in each coordinate, looking for an exact zero of the integer determinant.
Accepted if the faces are convex, all edge unfoldings (585) overlap, no two faces intersect, and the angle sums of N exceed 360 degrees.
Checked in floating point only; the exact check is check.py.

Usage: python3 python/negcurv/round_cf7.py      (reads runs/negcurv/CF7_*.jsonl; about 4 minutes)
"""
import os, sys, math, itertools, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import pick_run as PR
from run import Case
R = PR.load("CF7"); hits = [r for r in R.values() if r["nonover"] == 0 and r["J"] == 0]
P = Case("CF7"); full = P.full
quads = [f for f in P.F if len(f) == 4]
rng = np.random.default_rng(2)
def planar(W, f):
    a, b, c, d = (W[v] for v in f)
    return int(round(np.linalg.det(np.array([b - a, c - a, d - a], float)))) == 0
def ok(W):
    if not all(planar(W, f) for f in quads): return False
    Wf = W.astype(float)
    if P.cf.convex_margin(Wf) <= 0: return False
    rc, s, emb, _ = full.evaluate(Wf)
    if rc != 0 or emb <= 0 or s.min() <= 0: return False
    sums = P.Mv @ P.angles(Wf)
    return all(sums[v] > 2 * math.pi for v in P.N)
q1, q2 = quads
free = [v for v in q2 if v not in q1]
best = None
offs = list(itertools.product(range(-2, 3), repeat=3))
for r in hits:
    V = P.build(np.array(r["x"])); V = V - V.mean(0)
    a, b, c = V[q1[0]], V[q1[1]], V[q1[2]]
    nrm = np.cross(b - a, c - a); nrm /= np.linalg.norm(nrm)
    for it in range(150):
        # rotation: the face of q1 horizontal (constant z), at random about the z-axis
        e1 = np.cross(nrm, rng.normal(size=3)); e1 /= np.linalg.norm(e1); e2 = np.cross(nrm, e1)
        W0 = V @ np.array([e1, e2, nrm]).T
        W0 = W0 / np.abs(W0).max()
        for K in range(4, 31):
            if best and K >= best[0]: break
            W = np.round(W0 * K).astype(int)
            W[q1, 2] = int(round(W0[q1, 2].mean() * K))
            done = False
            for v in free:
                for o in offs:
                    W2 = W.copy(); W2[v] += o
                    if ok(W2):
                        best = (K, r["id"], W2.tolist()); print("K", K, r["id"], np.abs(W2).max(), flush=True); done = True; break
                if done: break
            if done: break
print(len(hits), "hits; best", best)
