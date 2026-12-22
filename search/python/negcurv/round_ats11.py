"""Round a shape of ATS11 from run.py all of whose edge unfoldings overlap to integer coordinates (keeping every face an acute triangle, and the polyhedron stacked).

In the same way as round_at10.py: turn it at random, scale it so that the largest absolute value of a coordinate is K, and round. Accepted if
every face angle is acute (a positive integer dot product; exact), the 8 tetrahedra point outwards and have disjoint interiors (exact),
the angle sums of N exceed 360 degrees, no two faces intersect, the 13,047 edge unfoldings left after line 1 overlap, and then all 495,360 do (floating point).
The cheap conditions are checked first, and K is tried from small to large. The exact checks are check.py and tools/stacked_check.py.

Usage: python3 python/negcurv/round_ats11.py <largest K> <number of rotations> [<number of hits to use>]
Output: records/ATS11_round.json (the coordinates with the least K)
"""
import json
import math
import os
import sys
from itertools import combinations

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "acute"))
import pick_run as PR  # noqa: E402
from lr_eval import LREvaluator  # noqa: E402
from paths import REPO, RESULTS  # noqa: E402
from run import Case  # noqa: E402
sys.path.insert(0, os.path.join(REPO, "tools"))
from stacked_check import det3, interiors_disjoint, sub  # noqa: E402

KMAX, TURNS = int(sys.argv[1]), int(sys.argv[2])
NHITS = int(sys.argv[3]) if len(sys.argv) > 3 else 6
R = PR.load("ATS11")
hits = sorted((r for r in R.values() if r["nonover"] == 0), key=lambda r: r["J"])
P = Case("ATS11")
full = LREvaluator(P.F, P.n, list(range(P.n)))          # with every vertex as a spike, all spanning trees (495,360)
F = np.array(P.F)
TETS = [tuple(int(v) for v in t) for t in P.stack.T.tolist()]
rng = np.random.default_rng(3)


def acute(W):
    for f in F:
        for i in range(3):
            a, b, c = W[f[i - 1]], W[f[i]], W[f[(i + 1) % 3]]
            if int(np.dot(a - b, c - b)) <= 0:
                return False
    return True


def stacked(W):
    V = [tuple(int(c) for c in v) for v in W]
    sgn = 1 if sum(det3(V[a], V[b], V[c]) for a, b, c in P.F) > 0 else -1
    for v, a, b, c in TETS:
        if -sgn * det3(sub(V[a], V[v]), sub(V[b], V[v]), sub(V[c], V[v])) <= 0:
            return False
    return all(interiors_disjoint([V[q] for q in TETS[i]], [V[q] for q in TETS[j]]) for i, j in combinations(range(len(TETS)), 2))


def ok(W):
    if not acute(W) or not stacked(W):
        return False
    Wf = W.astype(float)
    sums = P.Mv @ P.angles(Wf)
    if any(sums[v] <= 2 * math.pi for v in P.N):
        return False
    rc, emb = P.ev.embed(Wf)[:2]
    if rc != 0 or emb <= 0:
        return False
    if P.ev.evaluate(Wf).min() <= 0:                    # the edge unfoldings left after line 1 (13,047)
        return False
    s = full.evaluate(Wf)                               # all edge unfoldings (495,360)
    return s.min() > 0, float(s.min())


Ks = sorted({int(round(10 ** (1 + 3 * i / 60))) for i in range(61)} | set(range(10, 60)))
Ks = [k for k in Ks if k <= KMAX]
best = None
for r in hits[:NHITS]:
    V = P.build(np.array(r["x"]))
    V = V - V.mean(0)
    for it in range(TURNS):
        Qm, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        W0 = V @ Qm
        W0 = W0 / np.abs(W0).max()
        for K in Ks:
            if best and K >= best["K"]:
                break
            W = np.round(W0 * K).astype(int)
            res = ok(W)
            if res and res[0]:
                best = dict(K=K, from_run=r["id"], J=r["J"], depth=res[1], vertices=W.tolist())
                print("K", K, r["id"], "J", r["J"], "depth", round(res[1], 5), flush=True)
                json.dump(best, open(os.path.join(RESULTS, "ATS11_round.json"), "w"))
                break
print(len(hits), "hits; best K", best and best["K"])
