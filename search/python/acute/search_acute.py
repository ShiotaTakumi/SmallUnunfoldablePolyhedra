"""Search, by optimizing the coordinates, for acute triangulations (every face a triangle with every angle below 90 degrees) all of whose edge unfoldings overlap.

The same construction as python/search_tri.py (the evaluator in C++ gives the depth of overlap score_T of each spanning tree, minimized with CMA-ES),
with a penalty for acuteness added:
  J = sum_T max(0, m - score_T) + w * sum over angles of max(0, theta - theta_max) (theta in radians)
J = 0 means, in floating point, that every unfolding overlaps with depth at least m and every angle is at most theta_max. Nothing is proved here (a shape found is made integer and proved separately).

A type is an index into triangulations.json (n <= 9). For n = 10 or more they are enumerated by python/triangulations.py and put in runs/acute/.

Usage: python3 python/acute/search_acute.py <n> <type numbers,...|all|rest> <processes> <seconds> [--margin 0.02] [--emb 0.01] [--amax 88] [--w 10]
  rest: only the types with no record yet in runs/acute/A<n>_*.jsonl. With --cycle the types are run in turn (each process runs its own types in turn).
  The starting shape is the Tutte embedding moved onto the sphere, a star-shaped shape (it can be made for every type, checked for 7 to 10 vertices), with noise added (random if that fails).
Output: runs/acute/A<n>_<seed>.jsonl (one line per run of CMA-ES)
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from ceval import CEvaluator  # noqa: E402
from paths import DATA, ROOT  # noqa: E402
from search import cmaes  # noqa: E402

OUT = os.path.join(ROOT, "runs", "acute")


def load_triangulations(n):
    if n <= 9:
        return json.load(open(os.path.join(DATA, "triangulations.json")))[str(n)]
    path = os.path.join(OUT, f"tri{n}.json")
    if not os.path.exists(path):
        from triangulations import all_triangulations
        os.makedirs(OUT, exist_ok=True)
        json.dump([list(map(list, f)) for f in all_triangulations(n)], open(path, "w"))
    return json.load(open(path))


def build(x, n):
    V = np.zeros((n, 3))
    V[1] = [1, 0, 0]
    V[2, :2] = x[:2]
    V[3:] = np.asarray(x[2:]).reshape(n - 3, 3)
    return V


def gauge(V):
    """Move the coordinates V to the normal form of build (V0 = the origin, V1 = (1, 0, 0), V2 in the xy-plane) and return the variables x."""
    V = np.asarray(V, float) - V[0]
    e1 = V[1] / np.linalg.norm(V[1])
    w = V[2] - np.dot(V[2], e1) * e1
    e2 = w / np.linalg.norm(w)
    e3 = np.cross(e1, e2)
    W = V @ np.array([e1, e2, e3]).T / np.linalg.norm(V[1])
    return np.concatenate([W[2, :2], W[3:].ravel()])


def tutte_sphere(F, n, outer, s_mult):
    """The Tutte embedding with the face outer as the outer triangle (planar, no crossing edges), moved onto the sphere by inverse stereographic projection."""
    nb = {v: set() for v in range(n)}
    for f in F:
        for k in range(3):
            nb[f[k]].add(f[(k + 1) % 3])
            nb[f[(k + 1) % 3]].add(f[k])
    P = np.zeros((n, 2))
    for i, v in enumerate(F[outer]):
        a = math.pi / 2 + 2 * math.pi * i / 3
        P[v] = [math.cos(a), math.sin(a)]
    inner = [v for v in range(n) if v not in F[outer]]
    idx = {v: i for i, v in enumerate(inner)}
    A = np.zeros((len(inner), len(inner)))
    b = np.zeros((len(inner), 2))
    for v in inner:
        A[idx[v], idx[v]] = len(nb[v])
        for w in nb[v]:
            if w in idx:
                A[idx[v], idx[w]] -= 1
            else:
                b[idx[v]] += P[w]
    P[inner] = np.linalg.solve(A, b)
    Q = P * (s_mult / np.median(np.linalg.norm(P[inner], axis=1)))
    r2 = (Q ** 2).sum(1)
    return np.c_[2 * Q[:, 0], 2 * Q[:, 1], r2 - 1] / (r2 + 1)[:, None]


def star_start(F, n):
    """A starting shape that is star-shaped from the origin (every face faces outward: det(v_a, v_b, v_c) > 0). Then no two faces intersect."""
    for s_mult in (1.0, 0.7, 1.4, 0.5, 2.0, 0.35, 3.0):
        for outer in range(len(F)):
            X = tutte_sphere(F, n, outer, s_mult)
            d = np.array([np.linalg.det(X[f]) for f in F])
            if (d > 0).all():
                return X
            if (d < 0).all():
                return X * np.array([1.0, 1.0, -1.0])
    return None


def corner_angles(V, F):
    """The three angles (radians) of each face. F is an integer array of shape (m, 3)."""
    A, B, C = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    out = []
    for P, Q, R in ((A, B, C), (B, C, A), (C, A, B)):
        u, w = Q - P, R - P
        c = (u * w).sum(1) / (np.linalg.norm(u, axis=1) * np.linalg.norm(w, axis=1) + 1e-300)
        out.append(np.arccos(np.clip(c, -1, 1)))
    return np.stack(out, 1)


class Obj:
    def __init__(self, faces, n, margin, emb_min, amax_deg, w, hard=False):
        self.ce = CEvaluator(faces, n)
        self.F = np.array(faces, int)
        self.n, self.margin, self.emb_min = n, margin, emb_min
        self.amax, self.w = np.radians(amax_deg), w
        self.hard = hard        # True: a shape over the angle limit is treated as a shape that is not an embedding (worse than any acute shape)

    def __call__(self, x):
        V = build(x, self.n)
        if not np.all(np.isfinite(V)):
            return 1e12, None
        ang = corner_angles(V, self.F)
        pen = self.w * float(np.maximum(0.0, ang - self.amax).sum())
        if self.hard and pen > 0:
            # with more than 100,000 spanning trees, the penalty w is too weak compared with the overlap terms (at most about margin + 2 per tree),
            # and the angles went up to 99 degrees. With hard it becomes a constraint that may not be broken
            return 1e3 + 3.0 * self.ce.T + pen, None
        rc, s, emb, curv = self.ce.evaluate(V)
        if rc != 0 or emb < self.emb_min:
            # a shape that is not an embedding gets a value worse than any embedding (the overlap terms are at most about margin + 2 per spanning tree).
            # Before, it was only 1e3, and for 10 and 11 vertices with more than 100,000 spanning trees a shape that is not an embedding got a smaller value,
            # so CMA-ES moved there and the final shape was not an embedding.
            return 1e3 + 3.0 * self.ce.T + 1e2 * (self.emb_min - max(emb, -1.0)) + pen, None
        s = s.copy()
        return float(np.maximum(0.0, self.margin - s).sum()) + pen, s


def worker(args):
    n, kinds, seed, seconds, margin, emb_min, amax, w, cycle = args
    tri = load_triangulations(n)
    rng = np.random.default_rng(seed)
    objs = {}
    dim = 3 * n - 7
    out = os.path.join(OUT, f"A{n}_{seed}.jsonl")
    t0 = time.time()
    turn = 0
    with open(out, "a") as fp:
        while time.time() - t0 < seconds:
            if cycle:                                   # its own types in turn
                if not kinds:
                    break
                k = kinds[turn % len(kinds)]
                turn += 1
            else:
                k = kinds[rng.integers(len(kinds))]
            if k not in objs:                       # the evaluator of a type is made when it is used (for large n there are many spanning trees)
                objs[k] = Obj(tri[k], n, margin, emb_min, amax, w)
            obj = objs[k]
            x0 = None
            X = star_start(tri[k], n)
            for _ in range(5 if X is not None else 0):  # add a little noise to the star-shaped starting shape
                x = gauge(X) + rng.normal(0, 0.02, dim)
                if obj(x)[1] is not None:
                    x0 = x
                    break
            for _ in range(5000 if x0 is None and n <= 9 else 0 if x0 is not None else 200):
                x = rng.uniform(-1.5, 1.5, dim) * rng.choice([0.5, 1, 2])
                if obj(x)[1] is not None:
                    x0 = x
                    break
            if x0 is None:
                continue
            budget = int(os.environ.get("BUDGET", 0)) or {7: 12000, 8: 6000, 9: 4000}.get(n, 3000)
            (J, xb, s), ev = cmaes(obj, x0, rng.choice([0.05, 0.2, 0.5]), max_evals=budget, rng=rng)
            if s is None:
                continue
            V = build(xb, n)
            amax_found = float(np.degrees(corner_angles(V, obj.F).max()))
            rec = dict(n=n, kind=int(k), seed=seed, J=J, nonover=int((s <= 1e-9).sum()), T=int(len(s)),
                       min_score=float(s.min()), max_angle=amax_found, x=list(map(float, xb)), evals=ev)
            fp.write(json.dumps(rec) + "\n")
            fp.flush()


def main():
    from multiprocessing import Pool
    ap = argparse.ArgumentParser()
    ap.add_argument("n", type=int)
    ap.add_argument("kinds")
    ap.add_argument("nproc", type=int)
    ap.add_argument("seconds", type=float)
    ap.add_argument("--margin", type=float, default=0.02)
    ap.add_argument("--emb", type=float, default=0.01)
    ap.add_argument("--amax", type=float, default=88.0)
    ap.add_argument("--w", type=float, default=10.0)
    ap.add_argument("--cycle", action="store_true")
    a = ap.parse_args()
    tri = load_triangulations(a.n)
    if a.kinds == "rest":
        import glob
        done = set()
        for f in glob.glob(os.path.join(OUT, f"A{a.n}_*.jsonl")):
            for line in open(f):
                try:
                    done.add(json.loads(line)["kind"])
                except (json.JSONDecodeError, KeyError):
                    pass
        kinds = [k for k in range(len(tri)) if k not in done]
    else:
        kinds = list(range(len(tri))) if a.kinds == "all" else [int(t) for t in a.kinds.split(",")]
    os.makedirs(OUT, exist_ok=True)
    base = int(time.time()) % 100000 * 100
    print(f"n={a.n} types={len(kinds)} nproc={a.nproc} seconds={a.seconds} margin={a.margin} amax={a.amax} cycle={a.cycle}", flush=True)
    with Pool(a.nproc) as pool:
        jobs = [(a.n, kinds[i::a.nproc] if a.cycle else kinds, base + i, a.seconds, a.margin, a.emb, a.amax, a.w, a.cycle)
                for i in range(a.nproc)]
        pool.map(worker, jobs)


if __name__ == "__main__":
    main()
