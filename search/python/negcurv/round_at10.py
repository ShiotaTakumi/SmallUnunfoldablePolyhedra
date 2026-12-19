"""Round a shape of AT10 from run.py all of whose edge unfoldings overlap to integer coordinates (keeping every face an acute triangle).

Turn it at random, scale it so that the largest absolute value of a coordinate is K, and round. Accepted if
every face angle is acute (a positive integer dot product; exact), the angle sums of N exceed 360 degrees, no two faces intersect,
and all edge unfoldings (131,976) overlap (floating point). The cheap conditions are checked first, and K is tried from small to large.
The exact check is check.py.

Usage: python3 python/negcurv/round_at10.py <largest K> <number of rotations>
Output: records/AT10_round.json (the coordinates with the least K)
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import pick_run as PR  # noqa: E402
from ceval import CEvaluator  # noqa: E402
from paths import RESULTS  # noqa: E402
from run import Case  # noqa: E402

KMAX, TURNS = int(sys.argv[1]), int(sys.argv[2])
R = PR.load("AT10")
hits = sorted((r for r in R.values() if r["nonover"] == 0), key=lambda r: r["J"])
P = Case("AT10")
full = CEvaluator(P.F, P.n)
F = np.array(P.F)
rng = np.random.default_rng(3)


def acute(W):
    for f in F:
        for i in range(3):
            a, b, c = W[f[i - 1]], W[f[i]], W[f[(i + 1) % 3]]
            if int(np.dot(a - b, c - b)) <= 0:
                return False
    return True


def ok(W):
    if not acute(W):
        return False
    Wf = W.astype(float)
    sums = P.Mv @ P.angles(Wf)
    if any(sums[v] <= 2 * math.pi for v in P.N):
        return False
    rc, s, emb, _ = full.evaluate(Wf)
    return rc == 0 and emb > 0 and s.min() > 0, (float(s.min()) if rc == 0 else None)


Ks = sorted({int(round(10 ** (1 + 3 * i / 60))) for i in range(61)} | set(range(10, 60)))
Ks = [k for k in Ks if k <= KMAX]
best = None
for r in hits[:6]:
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
                json.dump(best, open(os.path.join(RESULTS, "AT10_round.json"), "w"))
                break
print(len(hits), "hits; best K", best and best["K"])
