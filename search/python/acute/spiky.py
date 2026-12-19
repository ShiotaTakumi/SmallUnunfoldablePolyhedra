"""Search for acute triangulations all of whose edge unfoldings overlap, starting from spiky shapes (thin triangular pyramids); up to 10 vertices, all spanning trees are checked.

The idea: a vertex of negative curvature cannot be a leaf, so 2 or more edges are cut there. If no vertex has an angle sum above 720 degrees,
the excess of edges of a spanning tree is (the number of vertices of positive curvature) - 2 (the sum of the curvatures is fixed at 720 degrees). Q has excess 1, T7 and CF7 have 2.
With acute triangles, only sharp isosceles triangles can be thin; a spike made of them has a sharp vertex of positive curvature at its tip and a vertex of negative curvature at its root.
So shapes with 3 or 4 sharp vertices (tips) and negative curvature at every other vertex are searched, starting from spiky shapes.

Candidates: triangulations with 7 to 10 vertices with at most 4 vertices of degree 4 or less (negative curvature with acute angles needs degree 5 or more).
The tips are the vertices of degree 4 or less; if there are fewer than 3, vertices of degree 5 are added (chosen anew each time).
One run:
  1. Preparation: the tips of the star-shaped starting shape (search_acute.star_start) are pushed far out, keeping their directions from the origin,
     and CMA-ES satisfies "every angle at most 86 degrees, angle sum at the tips at most 330 degrees, other angle sums at least 375 degrees, star-shaped from the origin"
     (the sum of the curvatures is fixed, so tips that are too thin leave the rest unable to be acute and of negative curvature; the thinness of the tips is left to the main stage).
  2. Main stage: CMA-ES minimizes search_acute.Obj (the depth of overlap of all spanning trees; penalty for acuteness w = 1000, almost a constraint).
  A run may also continue from the best shape of earlier runs. A numerical search only; nothing is proved.

Usage: python3 python/acute/spiky.py run <processes> <seconds> [--set a|b|all] [--seed0 S] [--wait PID]
         (--set a: everything up to 9 vertices, and the types with 10 vertices with at most 3 vertices of degree 4 or less. b: the other types with 10 vertices (4 tips).
          --wait: start after the process with that number has ended)
       python3 python/acute/spiky.py cands
       python3 python/acute/spiky.py summ
Output: runs/acute/spiky_<seed>.jsonl (one line per run)
"""
import argparse
import glob
import itertools
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from search import cmaes  # noqa: E402
from search_acute import OUT, Obj, build, corner_angles, gauge, load_triangulations, star_start  # noqa: E402

AMAX = 88.0
BUDGET = {7: 12000, 8: 6000, 9: 3000, 10: 1500}


def degrees(F, n):
    E = {frozenset((f[i], f[(i + 1) % 3])) for f in F for i in range(3)}
    d = [0] * n
    for e in E:
        for v in e:
            d[v] += 1
    return d


def candidates():
    """(n, type number, the list of sets of candidate tips)."""
    out = []
    for n in (7, 8, 9, 10):
        for k, F in enumerate(load_triangulations(n)):
            d = degrees(F, n)
            low = [v for v in range(n) if d[v] <= 4]
            if len(low) > 4:
                continue
            if len(low) >= 3:
                tipsets = [tuple(low)]
            else:
                five = [v for v in range(n) if d[v] == 5]
                tipsets = [tuple(low) + c for c in itertools.combinations(five, 3 - len(low))]
            out.append((n, k, tipsets))
    return out


def design_start(F, n, tips, h, rng, budget=4000, rest_deg=375.0):
    """A spiky starting shape (coordinates (n, 3)), or None if it cannot be made. rest_deg is the lower bound (degrees) on the angle sums at the vertices other than the tips."""
    X = star_start(F, n)
    if X is None:
        return None
    F = np.array(F)
    if np.linalg.det(X[F[0]]) < 0:
        F = F[:, [0, 2, 1]]
    nb = {v: set() for v in range(n)}
    for f in F:
        for i in range(3):
            nb[f[i]].add(f[(i + 1) % 3])
    X = X.copy()
    for t in tips:
        L = X[sorted(nb[t])]
        c = L.mean(0)
        r = np.linalg.norm(L - c, axis=1).mean()
        X[t] *= (np.linalg.norm(c) + h * r) / np.linalg.norm(X[t])   # pushed out in its direction from the origin (it stays star-shaped)
    tips = list(tips)
    rest = [v for v in range(n) if v not in tips]
    lim = math.radians(86.0)

    def f(x):
        V = x.reshape(n, 3)
        P = V[F]
        d = np.linalg.det(P) / np.prod(np.linalg.norm(P, axis=2), axis=1)
        if d.min() < 1e-3:
            return 1e3 + 1e3 * float(np.maximum(0.0, 1e-3 - d).sum()), None
        ang = corner_angles(V, F)
        S = np.bincount(F.ravel(), ang.ravel(), n)
        J = (10 * float(np.maximum(0.0, ang - lim).sum())
             + float(np.maximum(0.0, S[tips] - math.radians(330)).sum())
             + float(np.maximum(0.0, math.radians(rest_deg) - S[rest]).sum()))
        return J, True

    x0 = X.ravel() + rng.normal(0, 0.01, 3 * n)
    (J, xb, ok), _ = cmaes(f, x0, 0.05, max_evals=budget, rng=rng)
    if ok is None or J > 0:
        return None
    return xb.reshape(n, 3)


def make_obj(F, n, V):
    """An Obj with the faces oriented as in the embedding V."""
    for FF in (F, [[a, c, b] for a, b, c in F]):
        obj = Obj(FF, n, 0.02, 0.01, AMAX, 1000.0)
        if obj(gauge(V))[1] is not None:
            return obj
    return None


def worker(args):
    cands, seed, seconds = args
    rng = np.random.default_rng(seed)
    out = os.path.join(OUT, f"spiky_{seed}.jsonl")
    best = {}                                   # (n, k, tips) -> (the number without overlap, x, faces)
    t0 = time.time()
    turn = 0
    while time.time() - t0 < seconds:
        n, k, tipsets = cands[turn % len(cands)]
        turn += 1
        F = load_triangulations(n)[k]
        mine = [key for key in best if key[:2] == (n, k)]
        if mine and rng.random() < 0.5:         # continue from the best shape
            key = min(mine, key=lambda q: best[q][0])
            tips = key[2]
            _, xb0, FF = best[key]
            obj = Obj(FF, n, 0.02, 0.01, AMAX, 1000.0)
            x0 = np.array(xb0) + rng.normal(0, 0.005, 3 * n - 7)
            h = None
        else:
            tips = tipsets[rng.integers(len(tipsets))]
            h = float(rng.choice([3.0, 5.0, 8.0, 12.0]))
            V = design_start(F, n, tips, h, rng)
            if V is None:
                fp = open(out, "a")
                fp.write(json.dumps({"n": n, "kind": k, "tips": list(map(int, tips)), "h": h, "fail": "start"}) + "\n")
                fp.close()
                continue
            obj = make_obj(F, n, V)
            if obj is None:
                continue
            x0 = gauge(V)
        (J, xb, s), ev = cmaes(obj, x0, float(rng.choice([0.01, 0.03, 0.08])), max_evals=BUDGET[n], rng=rng)
        if s is None:
            continue
        V = build(xb, n)
        am = float(np.degrees(corner_angles(V, obj.F).max()))
        nonover = int((s <= 1e-9).sum())
        rec = {"n": n, "kind": k, "tips": list(map(int, tips)), "h": h, "seed": seed, "J": J, "nonover": nonover,
               "T": int(len(s)), "max_angle": am, "x": list(map(float, xb)), "faces": obj.F.tolist(), "evals": ev}
        with open(out, "a") as fp:
            fp.write(json.dumps(rec) + "\n")
        key = (n, k, tuple(tips))
        if am <= AMAX and (key not in best or nonover < best[key][0]):
            best[key] = (nonover, list(map(float, xb)), obj.F.tolist())


def summ():
    rows = {}
    runs = fails = 0
    for f in glob.glob(os.path.join(OUT, "spiky_*.jsonl")):
        for line in open(f):
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            if "fail" in r:
                fails += 1
                continue
            runs += 1
            key = (r["n"], r["kind"], tuple(r["tips"]))
            ok = r["max_angle"] <= AMAX
            b = rows.setdefault(key, [math.inf, None, 0, r["T"]])
            b[2] += 1
            if ok and r["nonover"] < b[0]:
                b[0], b[1] = r["nonover"], r["max_angle"]
    print(f"{runs} runs ({fails} without a starting shape)")
    for key, (nn, am, cnt, T) in sorted(rows.items(), key=lambda kv: (kv[1][0] / kv[1][3], kv[0]))[:25]:
        s = f"{nn} / {T} (largest angle {am:.2f} degrees)" if am is not None else "no run satisfied the acute angles"
        print(f"  {key[0]} vertices, type {key[1]}, tips {list(key[2])}: without overlap {s}, {cnt} runs")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "cands", "summ"])
    ap.add_argument("nproc", type=int, nargs="?", default=8)
    ap.add_argument("seconds", type=float, nargs="?", default=3600)
    ap.add_argument("--seed0", type=int, default=None)
    ap.add_argument("--wait", type=int, default=None)
    ap.add_argument("--set", choices=["a", "b", "all"], default="all")
    a = ap.parse_args()
    if a.cmd == "summ":
        return summ()
    cands = candidates()
    if a.set != "all":                          # separate the types with 10 vertices and 4 tips (one run is heavy)
        heavy = [c for c in cands if c[0] == 10 and len(c[2][0]) == 4]
        cands = [c for c in cands if c not in heavy] if a.set == "a" else heavy
    if a.cmd == "cands":
        for n in (7, 8, 9, 10):
            c = [x for x in cands if x[0] == n]
            print(f"{n} vertices: {len(c)} types, {sum(len(x[2]) for x in c)} sets of tips")
        return
    if a.wait:                                  # wait for the earlier search to end
        while True:
            try:
                os.kill(a.wait, 0)
            except OSError:
                break
            time.sleep(30)
    from multiprocessing import Pool
    os.makedirs(OUT, exist_ok=True)
    seed0 = a.seed0 if a.seed0 is not None else int(time.time()) % 100000 * 100
    print(f"{len(cands)} types, {a.nproc} processes, {a.seconds} s, seeds from {seed0}", flush=True)
    with Pool(a.nproc) as pool:
        pool.map(worker, [(cands[i::a.nproc], seed0 + i, a.seconds) for i in range(a.nproc)])


if __name__ == "__main__":
    main()
