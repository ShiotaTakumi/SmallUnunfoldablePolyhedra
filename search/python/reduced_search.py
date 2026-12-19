"""Search for polyhedra all of whose edge unfoldings overlap, with fewer spanning trees by the lemma on vertices of negative curvature (the graphs of Q, CF7 and T7).

Lemma (Demaine, Demaine and Eppstein 2020, Lemma 2.1): an edge unfolding that cuts only one edge at a vertex of negative curvature overlaps.
So, with N the set of vertices of negative curvature, the spanning trees (of cut edges) that have a vertex of N as a leaf need not be looked at.

One run:
  1. Choose starting coordinates that satisfy the constraints (margin of the embedding at least emb; for CF7, interior angles of the faces below pi - 0.02).
     Let N be the set of vertices of negative curvature of that shape, and use it only if N has 2 or more vertices.
  2. Keep only the spanning trees none of whose leaves is in N.
  3. Make the objective J = sum over the kept spanning trees of max(0, margin - score) small with CMA-ES. The curvature of the vertices of N at most -1 degree is added as a constraint that may not be broken.
  4. When J = 0, count again over all spanning trees (nonover_all).
The starting coordinates, margin, emb and CMA-ES are the same as in the search without this reduction (search.py, search_cf.py, search_tri.py).
Measured in floating point only; this is not a proof.

Usage: python3 python/reduced_search.py test                              whether the reduced evaluator gives the same scores as the full one
       python3 python/reduced_search.py run <Q|CF7|T7> <processes> <seconds>
        python3 python/reduced_search.py summ
       python3 python/reduced_search.py export                            write the shapes with 0 to records/reduced/found.json
Output: runs/reduced/<name>_<seed>.jsonl (one line per run)
"""
import glob
import json
import math
import os
import sys
import time

import numpy as np

import search
import search_cf
import search_tri
from ceval import CEvaluator
from paths import RESULTS, runs
from search import cmaes

KIND = {"CF7": (7, 23), "T7": (7, 3)}       # the number of vertices and the index in the lists of data/
NEG = math.radians(1.0)                      # the curvature of the vertices of N is at most -NEG
MARGIN, EMB = 0.02, 0.01
BUDGET = {"Q": 30000, "CF7": 20000, "T7": 12000}


class Reduced(CEvaluator):
    """The spanning trees of a CEvaluator, reduced to keep (an array of indices)."""

    def __init__(self, full, keep):
        self.__dict__.update(full.__dict__)
        keep = np.asarray(keep, int)
        T = full.T
        self.keep, self.T = keep, len(keep)
        self.trees = [full.trees[i] for i in keep]
        self.order = np.ascontiguousarray(full.order.reshape(T, -1)[keep]).ravel()
        self.par = np.ascontiguousarray(full.par.reshape(T, -1)[keep]).ravel()
        self.share = np.ascontiguousarray(full.share.reshape(T, -1)[keep])
        new = np.full(T, -1)
        new[keep] = np.arange(len(keep))
        w = np.nonzero(new[full.w_tree] >= 0)[0]
        ptr, cor = [0], []
        for k in w:
            cor.extend(full.w_corner[full.w_ptr[k]:full.w_ptr[k + 1]])
            ptr.append(len(cor))
        self.nw = len(w)
        self.w_tree = new[full.w_tree[w]].astype(np.int32)
        self.w_ptr, self.w_corner = np.array(ptr, np.int32), np.array(cor, np.int32)
        self.score, self.maxdep = np.zeros(self.T), np.zeros(self.T)
        self.curv, self.emb = np.zeros(self.n), np.zeros(1)


def leaves(full):
    """For each spanning tree (of cut edges), the set of its leaves."""
    out = []
    for t in full.trees:
        deg = np.zeros(full.n, int)
        for e in t:
            for v in full.edges[e]:
                deg[v] += 1
        assert deg.sum() == 2 * (full.n - 1) and deg.min() >= 1
        out.append(frozenset(np.nonzero(deg == 1)[0].tolist()))
    return out


class Problem:
    def __init__(self, name, rng):
        self.name = name
        if name == "Q":
            self.base = search.Objective("QP", MARGIN, EMB)
            self.faces, self.build = self.base.t["faces"], self.base.t["build"]
        else:
            n, k = KIND[name]
            if name == "CF7":
                self.faces = search_cf.load_polyhedra()[str(n)][k]
                self.base = search_cf.CFObj(self.faces, n, MARGIN, EMB, search_cf.vertex_order(self.faces, n, rng))
                self.build = self.base.build
            else:
                self.faces = search_tri.load_triangulations()[str(n)][k]
                self.base = search_tri.Obj(self.faces, n, MARGIN, EMB)
                self.build = lambda x: search_tri.build(x, n)
        self.full = self.base.ce
        self.leaf = leaves(self.full)
        self.cache = {}

    def start(self, rng):
        """Starting coordinates that satisfy the constraints, or None."""
        if self.name == "Q":
            return search.random_valid(self.base, 7, rng, scale=rng.choice([1.0, 2.0, 4.0]))
        n = KIND[self.name][0]
        for _ in range(20 if self.name == "CF7" else 5000):
            if self.name == "CF7":
                x = search_cf.sphere_embedding(self.faces, n, rng).ravel()
                x = x + rng.normal(scale=rng.choice([0.0, 0.05, 0.2]), size=x.shape)
            else:
                x = rng.uniform(-1.5, 1.5, 3 * n - 7) * rng.choice([0.5, 1, 2])
            if self.base(x)[1] is not None:
                return x
        return None

    def negative(self, x):
        _, _, _, curv = self.full.evaluate(self.build(x))
        return frozenset(np.nonzero(curv < -NEG)[0].tolist())

    def reduced(self, N):
        if N not in self.cache:
            self.cache[N] = Reduced(self.full, [i for i, l in enumerate(self.leaf) if not l & N])
        return self.cache[N]

    def objective(self, N):
        ev, idx = self.reduced(N), sorted(N)

        def f(x):
            V = self.build(x)
            if V is None or not np.all(np.isfinite(V)):
                return 1e6, None
            if self.name == "CF7":
                cm = self.base.convex_margin(V)
                if cm < 0:
                    return 2e3 - 1e2 * cm, None
            rc, s, emb, curv = ev.evaluate(V)
            if rc != 0 or emb < EMB:
                return 1e3 + 1e2 * (EMB - max(emb, -1.0)), None
            lack = float(np.maximum(0.0, curv[idx] + NEG).sum())
            if lack > 0:
                return 5e2 + 1e2 * lack, None
            return float(np.maximum(0.0, MARGIN - s).sum()), s.copy()
        return f, ev


def worker(args):
    name, seed, seconds = args
    rng = np.random.default_rng(seed)
    P = Problem(name, rng)
    path = os.path.join(runs("reduced"), f"{name}_{seed}.jsonl")
    t0 = time.time()
    with open(path, "a") as fp:
        while time.time() - t0 < seconds:
            x0 = P.start(rng)
            if x0 is None:
                continue
            N = P.negative(x0)
            if len(N) < 2:
                continue
            f, ev = P.objective(N)
            (J, x, s), evals = cmaes(f, x0, rng.choice([0.05, 0.2, 0.5]), max_evals=BUDGET[name], rng=rng)
            if s is None:
                continue
            V = P.build(x)
            full = P.full.evaluate(V)[1]
            fp.write(json.dumps(dict(name=name, seed=seed, N=sorted(N), T=P.full.T, T_reduced=ev.T, J=J,
                                     nonover=int((s <= 1e-9).sum()), nonover_all=int((full <= 1e-9).sum()),
                                     evals=evals, sec=round(time.time() - t0, 1), V=np.asarray(V).tolist())) + "\n")
            fp.flush()


def test():
    rng = np.random.default_rng(0)
    for name in ("Q", "CF7", "T7"):
        P, checked, trees, killed = Problem(name, rng), 0, 0, 0
        while checked < 200:
            x = P.start(rng)
            if x is None:
                continue
            N = P.negative(x)
            V = P.build(x)
            full = P.full.evaluate(V)[1].copy()
            ev = P.reduced(N)
            s = ev.evaluate(V)[1]
            assert np.array_equal(full[ev.keep], s)                          # the kept spanning trees have the same scores
            rest = np.setdiff1d(np.arange(P.full.T), ev.keep)
            assert np.all(full[rest] > 0)                                    # the removed spanning trees all overlap (the lemma)
            checked, trees, killed = checked + 1, trees + P.full.T, killed + len(rest)
        print(f"{name}: the same on {checked} shapes; the {killed} / {trees} removed spanning trees all overlapped")


def summ():
    for name in ("Q", "CF7", "T7"):
        R = [json.loads(l) for f in sorted(glob.glob(os.path.join(runs("reduced"), f"{name}_*.jsonl"))) for l in open(f)]
        if not R:
            continue
        hit = [r for r in R if r["nonover"] == 0]
        ok = [r for r in hit if r["nonover_all"] == 0]
        print(f"{name}: {len(R)} runs, {len(hit)} with 0 kept spanning trees without overlap, {len(ok)} with 0 also over all spanning trees")
        for N in sorted({tuple(r["N"]) for r in ok}):
            Q = [r for r in ok if tuple(r["N"]) == N]
            print(f"    N = {N}: {len(Q)} runs, spanning trees looked at {Q[0]['T_reduced']} / {Q[0]['T']}")


def export():
    """Collect the shapes with 0 (counted again over all spanning trees) by type and write them. The coordinates stay in floating point."""
    out = {}
    for name in ("Q", "CF7", "T7"):
        R = [json.loads(l) for f in sorted(glob.glob(os.path.join(runs("reduced"), f"{name}_*.jsonl"))) for l in open(f)]
        P = Problem(name, np.random.default_rng(0))
        out[name] = dict(runs=len(R), faces=[list(map(int, f)) for f in P.faces], spanning_trees=P.full.T,
                         found=[dict(N=r["N"], trees_examined=r["T_reduced"], V=r["V"]) for r in R if r["nonover_all"] == 0])
    os.makedirs(os.path.join(RESULTS, "reduced"), exist_ok=True)
    with open(os.path.join(RESULTS, "reduced", "found.json"), "w") as fp:
        json.dump(out, fp, indent=1)
        fp.write("\n")
    print({k: (v["runs"], len(v["found"])) for k, v in out.items()})


if __name__ == "__main__":
    if sys.argv[1] == "test":
        test()
    elif sys.argv[1] == "export":
        export()
    elif sys.argv[1] == "summ":
        summ()
    else:
        from multiprocessing import Pool
        name, nproc, seconds = sys.argv[2], int(sys.argv[3]), float(sys.argv[4])
        base = int(time.time()) % 100000 * 100
        with Pool(nproc) as pool:
            pool.map(worker, [(name, base + i, seconds) for i in range(nproc)])
