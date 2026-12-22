"""From the logs of run.py, pick one run that reached 0, and write its chain from the starting shape (all the runs it continued from) to records/<name>_run.json.

For the chosen shape, all edge unfoldings, including those removed at the start, are unfolded again and checked to overlap (floating point; not a proof).
Each shape of each stage gets the state of each edge unfolding left after the removals (0 no overlap, 1 unfolded and overlapping, 2 removed by the angle sums).

Usage: python3 python/negcurv/pick_run.py list <name>
       python3 python/negcurv/pick_run.py write <name> <seed> <number>
"""
import base64
import glob
import json
import math
import os
import sys
import zlib

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run import OUT, THR, Case  # noqa: E402
from paths import RESULTS  # noqa: E402


def load(name):
    R = {}
    for f in glob.glob(os.path.join(OUT, f"{name}_*.jsonl")):
        for line in open(f):
            try:
                r = json.loads(line)
                R[tuple(r["id"])] = r
            except json.JSONDecodeError:
                pass
    return R


def chain(R, r):
    out = [r]
    while out[0]["parent"]:
        out.insert(0, R[tuple(out[0]["parent"])])
    return out


def all_overlap(P, V):
    """Of all edge unfoldings (including those removed at the start), the number without overlap, and the total."""
    if P.full is not None:
        s = P.full.evaluate(V)[1]
    elif P.n > 10:
        # CEvaluator cannot handle the 495,360 spanning trees of ATS11 (11 vertices): use the evaluator of the LR trees with every vertex as a spike, which gives all spanning trees
        from lr_eval import LREvaluator
        s = LREvaluator(P.F, P.n, list(range(P.n))).evaluate(V)
    else:
        from ceval import CEvaluator
        s = CEvaluator(P.F, P.n).evaluate(V)[1]
    return int((s <= 1e-9).sum()), len(s), float(s.min())


def main():
    cmd, name = sys.argv[1], sys.argv[2]
    R = load(name)
    hits = [r for r in R.values() if r["nonover"] == 0]        # J = 0 means that every overlap has depth at least 0.02
    if cmd == "list":
        P = Case(name)
        for r in sorted(hits, key=lambda r: len(chain(R, r)))[:40]:
            c = chain(R, r)
            V = P.build(np.array(r["B"][-1]["x"]))
            t = P.angles(V)
            print(r["id"], "J", r["J"], "chain", len(c), "evals", sum(q["evals"] for q in c), "without overlap", [([k["free"] for k in q["B"] if "free" in k] or [None])[:1] + [q["nonover"]] for q in c][:6],
                  "removable at the end", r["ex"], "/", P.T, "least angle %.2f deg" % math.degrees(t.min()), "angle sums of N", np.degrees(P.Mv @ t)[P.N].round().astype(int).tolist())
        return
    r = R[int(sys.argv[3]), int(sys.argv[4])]
    P, c = Case(name), chain(R, r)
    last = P.build(np.array(r["B"][-1]["x"]))
    bad, total, depth = all_overlap(P, last)
    assert bad == 0, bad
    keys, base = [], 0
    per = max(5, 200 // len(c))                                # for a long chain, thin out the shapes of each run (about 200 in all)
    for j, q in enumerate(c):
        B = q["B"] if len(q["B"]) <= per else [q["B"][i] for i in sorted(set(np.linspace(0, len(q["B"]) - 1, per).round().astype(int).tolist()))]
        for k in B:
            V = P.build(np.array(k["x"]))
            J, s, ex = P.value(V)
            if s is None:                                       # skip shapes that touch a constraint slightly because the coordinates were rounded for the log
                continue
            if P.kind == "acute":
                s = P.ev.evaluate(V)
            st = np.where(ex, 2, np.where(s > 1e-9, 1, 0)).astype(np.uint8)
            keys.append(dict(e=base + k["e"], run=j, V=np.round(V, 5).tolist(), free=int((st == 0).sum()), ex=int(ex.sum()), st=st))
        base += q["evals"]
    A = [dict(e=k["e"], V=np.round(P.build(np.array(k["x"])), 5).tolist()) for k in c[0]["A"]]
    st = np.array([k.pop("st") for k in keys])
    edges = [list(map(int, e)) for e in (P.ev.E if P.kind == "acute" else P.ev.edges)]
    trees = P.ev.trees.tolist() if P.kind == "acute" else [sorted(map(int, t)) for t in P.ev.trees]
    out = dict(name=name, faces=P.F, N=P.N, total=total, T=P.T, thr=360 + math.degrees(THR), depth=depth, runs=len(c), evals=base, ids=[q["id"] for q in c],
               edges=edges, trees="".join(chr(48 + e) for t in trees for e in t), A=A, B=keys,
               status=base64.b64encode(zlib.compress(st.tobytes(), 9)).decode(), paper=np.round(P.V0, 5).tolist())
    with open(os.path.join(RESULTS, f"{name}_run.json"), "w") as fp:
        json.dump(out, fp, separators=(",", ":"))
        fp.write("\n")
    print(name, "all edge unfoldings", total, "without overlap", bad, "shallowest overlap %.4f" % depth, "chain", len(c), "A", len(A), "B", len(keys), "evals", base)


if __name__ == "__main__":
    main()
