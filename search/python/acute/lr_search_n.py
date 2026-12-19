"""Search for polyhedra whose faces are all acute triangles and all of whose edge unfoldings overlap, among the types with 8 to 14 vertices that have 3 to 6 spikes
and negative curvature at every other vertex (runs/acute/lr_cands.json, lr_cands2.json). The same construction as lr_search.py (15 vertices only), with the number of vertices and of spikes as parameters.

Types with 16 or more vertices are not accepted.
The lists of types are made by lr_cands.py (11 to 14 vertices, 3 or 4 spikes) and lr_cands2.py (8 to 10 vertices, and 11 to 13 vertices with 5 or 6 spikes).

  Constraints that may not be broken: every angle at most amax, the angle sum at every vertex other than the spikes at least 360 degrees + neg (1 degree), the margin of the embedding in 3 dimensions at least emb (0.01).
  Objective: J = sum over the LR trees of max(0, margin - score). J = 0 means, in floating point, that the unfolding of every LR tree overlaps with depth at least margin
  (every vertex other than the spikes has negative curvature, so the edge unfoldings without overlap are LR trees). Nothing is proved here (a shape found is made integer and checked separately).
One run as in lr_search.py (a new run starts from the spiky starting shape; a continued run starts from one of the best shapes of its type).
For new runs, the types with fewer runs so far are chosen first.

Usage: python3 python/acute/lr_search_n.py run <n> <spikes k> <processes> <seconds> [--amax 88] [--emb 0.01] [--margin 0.02] [--evals 4000] [--pcont 0.5] [--ntop 12]
       (--emb is the margin of the embedding, --margin that of the depth of overlap; runs with other values should be kept apart with LRN_OUT)
        python3 python/acute/lr_search_n.py summ [<n> <k>]
Output: runs/acute/lrn_<n>_<k>_<seed>.jsonl (one line per run). Shapes with 0 LR trees without overlap are also written to runs/acute/lrn_found.jsonl.
        The folder can be changed with the environment variable LRN_OUT (for trial runs).
"""
import argparse
import glob
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from lr_cands import CANDS  # noqa: E402
from lr_eval import LREvaluator  # noqa: E402
from search import cmaes  # noqa: E402
from search_acute import OUT, build, corner_angles, gauge  # noqa: E402
from spiky import design_start  # noqa: E402

OUT = os.environ.get("LRN_OUT", OUT)
NMAX = 14                    # 16 or more vertices are not run (15 vertices: lr_search.py)


def types_of(n, k):
    """The list of types: from lr_cands.json (11 to 14 vertices, 3 or 4 spikes) and lr_cands2.json (8 to 10 vertices, and 11 to 13 vertices with 5 or 6 spikes)."""
    assert 8 <= n <= NMAX, "only 8 to 14 vertices are run"
    rows = [r for r in json.load(open(CANDS)) if r["n"] == n and r["k"] == k]
    cands2 = os.path.join(os.path.dirname(CANDS), "lr_cands2.json")
    if os.path.exists(cands2):
        rows += [r for r in json.load(open(cands2)) if r["n"] == n and r["k"] == k]
    assert rows and all(len(r["faces"]) == 2 * n - 4 for r in rows)
    return rows


class LRObj:
    def __init__(self, faces, n, tips, margin=0.02, emb_min=0.01, amax_deg=88.0, neg_deg=1.0):
        self.n = n
        self.ev = LREvaluator(faces, n, tips)
        assert not self.ev.capped
        self.F = np.array(self.ev.F, int)
        self.tips = list(tips)
        self.rest = [v for v in range(n) if v not in self.tips]
        self.margin, self.emb_min = margin, emb_min
        self.amax, self.neg = math.radians(amax_deg), 2 * math.pi + math.radians(neg_deg)
        self.big = 1e3 + 3.0 * self.ev.T          # a shape that breaks a constraint gets a value worse than any shape that satisfies them

    def check(self, V):
        ang = corner_angles(V, self.F)
        S = np.bincount(self.F.ravel(), ang.ravel(), self.n)
        return (float(np.maximum(0.0, ang - self.amax).sum()), float(np.maximum(0.0, self.neg - S[self.rest]).sum()),
                ang, S)

    def __call__(self, x):
        V = build(x, self.n)
        if not np.all(np.isfinite(V)):
            return 1e12, None
        over, lack, _, _ = self.check(V)
        if over > 0 or lack > 0:
            return self.big + 2e2 + 1e3 * over + 1e2 * lack, None
        rc, emb, _ = self.ev.embed(V)
        if rc != 0 or emb < self.emb_min:
            return self.big + 1e2 * (self.emb_min - max(emb, -1.0)), None
        s = self.ev.evaluate(V, stop=self.margin)
        return float(np.maximum(0.0, self.margin - s).sum()), s.copy()


def read_all(n, k):
    """(the best record of each type, the number of runs of each type, including runs where no starting shape could be made)."""
    best, tries = {}, {}
    for f in glob.glob(os.path.join(OUT, f"lrn_{n}_{k}_[0-9]*.jsonl")):
        for line in open(f):
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            tries[r["type"]] = tries.get(r["type"], 0) + 1
            if "fail" in r:
                continue
            key = (r["nonover"], r["J"])
            if r["type"] not in best or key < best[r["type"]][0]:
                best[r["type"]] = (key, r)
    return best, tries


def worker(args):
    n, k, seed, seconds, evals, pcont, ntop, amax, emb_min, margin = args
    types = types_of(n, k)
    rng = np.random.default_rng(seed)
    out = os.path.join(OUT, f"lrn_{n}_{k}_{seed}.jsonl")
    objs = {}
    t0 = time.time()

    def log(d):
        with open(out, "a") as fp:
            fp.write(json.dumps(d) + "\n")

    while time.time() - t0 < seconds:
        best, tries = read_all(n, k)
        top = [r for _, r in sorted(best.values(), key=lambda t: t[0])][:ntop] if rng.random() < pcont else []
        if top:
            w = 1.0 / np.arange(1, len(top) + 1)
            src = top[rng.choice(len(top), p=w / w.sum())]
            ti = src["type"]
            x0 = np.array(src["x"]) + rng.normal(0, 0.002, 3 * n - 7)
            h, rest, sigma = None, None, float(rng.choice([0.003, 0.01, 0.03]))
            parent = [src["seed"], src["sec"], src["nonover"]]
        else:                                    # a new start: types with fewer runs first
            cnt = np.array([tries.get(i, 0) for i in range(len(types))], float)
            p = 1.0 / (1.0 + cnt) ** 2
            ti = int(rng.choice(len(types), p=p / p.sum()))
            h = float(rng.choice([3.0, 5.0, 8.0, 12.0]))
            rest = float(rng.choice([362.0, 365.0, 370.0, 375.0]))
            sigma, parent = float(rng.choice([0.01, 0.03, 0.08])), None
        r = types[ti]
        if ti not in objs:
            if len(objs) > 40:                   # do not keep too many evaluators
                objs.clear()
            objs[ti] = LRObj(r["faces"], n, r["tips"], margin=margin, emb_min=emb_min, amax_deg=amax)
        obj = objs[ti]
        if not top:
            V = design_start(r["faces"], n, r["tips"], h, rng, budget=20000, rest_deg=rest)
            if V is None or obj(gauge(V))[1] is None:
                log({"n": n, "k": k, "type": ti, "h": h, "rest": rest, "fail": "start"})
                continue
            x0 = gauge(V)
        (J, xb, s), ne = cmaes(obj, x0, sigma, max_evals=evals, rng=rng)
        if s is None:
            log({"n": n, "k": k, "type": ti, "h": h, "rest": rest, "parent": parent, "fail": "cma"})
            continue
        V = build(xb, n)
        over, lack, ang, S = obj.check(V)
        rc, emb, _ = obj.ev.embed(V)
        nonover = int((s <= 1e-9).sum())
        rec = {"n": n, "k": k, "type": ti, "tips": r["tips"], "h": h, "rest": rest, "sigma": sigma, "amax": amax,
               "emb_min": emb_min, "margin": margin, "parent": parent, "seed": seed, "J": J, "nonover": nonover, "T": int(len(s)),
               "max_angle": float(np.degrees(ang.max())), "min_rest_sum": float(np.degrees(S[obj.rest].min())),
               "max_tip_sum": float(np.degrees(S[obj.tips].max())), "emb": emb, "x": list(map(float, xb)),
               "faces": obj.F.tolist(), "evals": ne, "sec": round(time.time() - t0, 1)}
        log(rec)
        if nonover == 0:
            with open(os.path.join(OUT, "lrn_found.jsonl"), "a") as fp:
                fp.write(json.dumps(rec) + "\n")


def summ(n=None, k=None):
    keys = sorted({tuple(map(int, os.path.basename(f).split("_")[1:3])) for f in glob.glob(os.path.join(OUT, "lrn_*_*_[0-9]*.jsonl"))})
    for (nn, kk) in keys:
        if n is not None and (nn, kk) != (n, k):
            continue
        best, tries = read_all(nn, kk)
        ntypes = len(types_of(nn, kk))
        rows = sorted(best.values(), key=lambda t: t[0])
        print(f"{nn} vertices, {kk} spikes: of {ntypes} types, {len(tries)} run, {len(best)} with a shape that satisfies the constraints, {sum(tries.values())} runs in all")
        for _, r in rows[:6]:
            print(f"  type {r['type']}: LR trees without overlap {r['nonover']:,} / {r['T']:,} (J = {r['J']:.3g}, largest angle {r['max_angle']:.2f} degrees, "
                  f"least angle sum other than the spikes {r['min_rest_sum']:.1f} degrees, margin of the embedding {r['emb']:.3f})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "summ"])
    ap.add_argument("n", type=int, nargs="?")
    ap.add_argument("k", type=int, nargs="?")
    ap.add_argument("nproc", type=int, nargs="?", default=8)
    ap.add_argument("seconds", type=float, nargs="?", default=3600)
    ap.add_argument("--amax", type=float, default=88.0)
    ap.add_argument("--emb", type=float, default=0.01)
    ap.add_argument("--margin", type=float, default=0.02)
    ap.add_argument("--evals", type=int, default=4000)
    ap.add_argument("--pcont", type=float, default=0.5)
    ap.add_argument("--ntop", type=int, default=12)
    ap.add_argument("--seed0", type=int, default=None)
    a = ap.parse_args()
    if a.cmd == "summ":
        return summ(a.n, a.k)
    from multiprocessing import Pool
    ntypes = len(types_of(a.n, a.k))
    os.makedirs(OUT, exist_ok=True)
    seed0 = a.seed0 if a.seed0 is not None else int(time.time()) % 100000 * 100
    print(f"{a.n} vertices, {a.k} spikes, {ntypes} types, {a.nproc} processes, {a.seconds} s, angle limit {a.amax} degrees, {a.evals} evaluations per run, seeds from {seed0}", flush=True)
    with Pool(a.nproc) as pool:
        pool.map(worker, [(a.n, a.k, seed0 + i, a.seconds, a.evals, a.pcont, a.ntop, a.amax, a.emb, a.margin) for i in range(a.nproc)])


if __name__ == "__main__":
    main()
