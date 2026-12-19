"""Search for polyhedra all of whose edge unfoldings overlap, by optimizing the coordinates.

Types:
  QP  quadrangular pyramid (5 vertices, 5 faces)
  TB  triangular bipyramid (5 vertices, 6 faces)
  PP  pentagonal pyramid (6 vertices, 6 faces)
  AW  triangular prism with one diagonal added (6 vertices, 6 faces, 2 quadrilaterals)

Objective J = sum_T max(0, m - score_T). score_T > 0 is the depth of the overlap, and score_T <= 0 is
minus the margin to an overlap. J = 0 means that every edge unfolding overlaps with depth at least m.
"""
import json
import os
import sys
import time
import numpy as np
from ceval import CEvaluator

TYPES = {}


def register(name, n, faces, dim):
    def deco(fn):
        TYPES[name] = dict(n=n, faces=faces, dim=dim, build=fn)
        return fn
    return deco


@register("QP", 5, [[0, 1, 2, 3], [4, 0, 1], [4, 1, 2], [4, 2, 3], [4, 3, 0]], 7)
def build_qp(x):
    a = [x[0], x[1], 0]
    b = [0, 0, 0]
    c = [x[2], x[3], 0]
    d = [1, 0, 0]
    p = [x[4], x[5], x[6]]
    return np.array([a, b, c, d, p], float)


@register("TB", 5, [[3, 0, 1], [3, 1, 2], [3, 2, 0], [4, 1, 0], [4, 2, 1], [4, 0, 2]], 8)
def build_tb(x):
    return np.array([[0, 0, 0], [1, 0, 0], [x[0], x[1], 0],
                     [x[2], x[3], x[4]], [x[5], x[6], x[7]]], float)


@register("PP", 6, [[0, 1, 2, 3, 4], [5, 0, 1], [5, 1, 2], [5, 2, 3], [5, 3, 4], [5, 4, 0]], 9)
def build_pp(x):
    return np.array([[0, 0, 0], [1, 0, 0], [x[0], x[1], 0], [x[2], x[3], 0],
                     [x[4], x[5], 0], [x[6], x[7], x[8]]], float)


@register("AW", 6, [[0, 1, 2], [5, 4, 3], [0, 1, 4], [0, 4, 3], [1, 2, 5, 4], [2, 0, 3, 5]], 9)
def build_aw(x):
    a = np.array([0.0, 0, 0])
    b = np.array([1.0, 0, 0])
    c = np.array([x[0], x[1], 0])
    d = np.array([x[2], x[3], x[4]])
    e = np.array([x[5], x[6], x[7]])
    n1 = np.cross(b - c, e - c)
    n2 = np.cross(a - c, d - c)
    u = np.cross(n1, n2)
    nu = np.linalg.norm(u)
    u = u / nu if nu > 1e-12 else np.array([0, 0, 1.0])
    f = c + x[8] * u
    return np.array([a, b, c, d, e, f], float)


# ---------------------------------------------------------------- objective

class Objective:
    def __init__(self, tname, margin=0.02, emb_min=0.01):
        t = TYPES[tname]
        self.t = t
        self.ce = CEvaluator(t["faces"], t["n"])
        self.margin = margin
        self.emb_min = emb_min

    def __call__(self, x):
        V = self.t["build"](x)
        if not np.all(np.isfinite(V)):
            return 1e6, None
        rc, s, emb, curv = self.ce.evaluate(V)
        if rc != 0 or emb < self.emb_min:
            pen = 1e3 + 1e2 * (self.emb_min - max(emb, -1.0))
            return pen, None
        s = s.copy()
        J = float(np.maximum(0.0, self.margin - s).sum())
        return J, s


# ---------------------------------------------------------------- CMA-ES

def cmaes(f, x0, sigma0, max_evals=20000, rng=None, ftarget=0.0):
    rng = rng or np.random.default_rng()
    N = len(x0)
    lam = 4 + int(3 * np.log(N))
    mu = lam // 2
    w = np.log(mu + 0.5) - np.log(np.arange(1, mu + 1))
    w /= w.sum()
    mueff = 1 / np.sum(w ** 2)
    cc = (4 + mueff / N) / (N + 4 + 2 * mueff / N)
    cs = (mueff + 2) / (N + mueff + 5)
    c1 = 2 / ((N + 1.3) ** 2 + mueff)
    cmu = min(1 - c1, 2 * (mueff - 2 + 1 / mueff) / ((N + 2) ** 2 + mueff))
    damps = 1 + 2 * max(0, np.sqrt((mueff - 1) / (N + 1)) - 1) + cs
    chiN = np.sqrt(N) * (1 - 1 / (4 * N) + 1 / (21 * N ** 2))
    xm = np.array(x0, float)
    sigma = sigma0
    pc = np.zeros(N)
    ps = np.zeros(N)
    B = np.eye(N)
    D = np.ones(N)
    C = np.eye(N)
    evals = 0
    best = (np.inf, None, None)
    it = 0
    stall = 0
    while evals < max_evals:
        it += 1
        Z = rng.standard_normal((lam, N))
        Y = Z * D @ B.T
        X = xm + sigma * Y
        fs = []
        for x in X:
            J, s = f(x)
            fs.append(J)
            evals += 1
            if J < best[0]:
                best = (J, x.copy(), s)
                stall = 0
        if best[0] <= ftarget:
            break
        idx = np.argsort(fs)
        xold = xm
        xm = X[idx[:mu]].T @ w
        ymean = (xm - xold) / sigma
        Cinvsqrt = B @ np.diag(1 / D) @ B.T
        ps = (1 - cs) * ps + np.sqrt(cs * (2 - cs) * mueff) * Cinvsqrt @ ymean
        hsig = np.linalg.norm(ps) / np.sqrt(1 - (1 - cs) ** (2 * evals / lam)) / chiN < 1.4 + 2 / (N + 1)
        pc = (1 - cc) * pc + hsig * np.sqrt(cc * (2 - cc) * mueff) * ymean
        artmp = (X[idx[:mu]] - xold) / sigma
        C = ((1 - c1 - cmu) * C + c1 * (np.outer(pc, pc) + (1 - hsig) * cc * (2 - cc) * C)
             + cmu * artmp.T @ np.diag(w) @ artmp)
        sigma *= np.exp((cs / damps) * (np.linalg.norm(ps) / chiN - 1))
        C = np.triu(C) + np.triu(C, 1).T
        Dsq, B = np.linalg.eigh(C)
        D = np.sqrt(np.maximum(Dsq, 1e-20))
        stall += 1
        if sigma * D.max() < 1e-10 or sigma > 1e4 or stall > 200 + 30 * N:
            break
    return best, evals


# ---------------------------------------------------------------- running

def random_valid(obj, dim, rng, scale=2.0, tries=10000):
    for _ in range(tries):
        x = rng.uniform(-scale, scale, dim)
        x = x + 0.5 * rng.standard_normal(dim) * (rng.random() < 0.3)
        J, s = obj(x)
        if s is not None:
            return x
    return None


def worker(args):
    tname, seed, seconds, outdir, margin = args[:5]
    emb_min = args[5] if len(args) > 5 else 0.01
    rng = np.random.default_rng(seed)
    obj = Objective(tname, margin=margin, emb_min=emb_min)
    dim = TYPES[tname]["dim"]
    t0 = time.time()
    path = os.path.join(outdir, f"{tname}_{seed}.jsonl")
    with open(path, "a") as fp:
        while time.time() - t0 < seconds:
            x0 = random_valid(obj, dim, rng, scale=rng.choice([1.0, 2.0, 4.0]))
            if x0 is None:
                continue
            sigma0 = rng.choice([0.05, 0.2, 0.5])
            (J, x, s), ev = cmaes(obj, x0, sigma0, max_evals=30000, rng=rng)
            if s is None:
                continue
            rec = dict(type=tname, seed=seed, J=J, nonover=int((s <= 1e-9).sum()),
                       below_margin=int((s < margin).sum()), min_score=float(s.min()),
                       x=list(map(float, x)), evals=ev)
            fp.write(json.dumps(rec) + "\n")
            fp.flush()
    return path


if __name__ == "__main__":
    from multiprocessing import Pool
    tname = sys.argv[1]
    nproc = int(sys.argv[2])
    seconds = float(sys.argv[3])
    margin = float(sys.argv[4]) if len(sys.argv) > 4 else 0.02
    emb_min = float(sys.argv[5]) if len(sys.argv) > 5 else 0.01
    from paths import runs
    outdir = runs("four_types" if len(sys.argv) <= 5 else f"four_types_emb{emb_min}")
    base = int(time.time()) % 100000 * 100
    with Pool(nproc) as pool:
        pool.map(worker, [(tname, base + i, seconds, outdir, margin, emb_min) for i in range(nproc)])
