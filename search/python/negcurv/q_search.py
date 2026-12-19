"""The search for Q by the procedure of the paper: fix the vertices N = {d, p} to be made of negative curvature, remove edge unfoldings by the angle sums for each shape, and put only the rest into the objective.

  The starting shape is random (only shapes where faces intersect are rejected).
  Stage A: move until d and p have negative curvature. Stage B: keep the curvature negative and move until all the rest overlap.
  The removed edge unfoldings are also all unfolded and asserted to overlap (depth of overlap > 0).
For each run that reaches 0, all the best intermediate shapes are written to runs/negcurv/q_<seed>.jsonl. Measured in floating point only; this is not a proof.

Usage: python3 python/negcurv/q_search.py <processes> <seconds> [<first seed>]
"""
import json, math, os, sys, time
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from paths import runs  # noqa: E402
from search import cmaes, TYPES, Objective  # noqa: E402

OUT = runs("negcurv")
F = [[3, 2, 1, 0], [4, 0, 1], [4, 1, 2], [4, 2, 3], [4, 3, 0]]
NEG, MARGIN, EMB, N = math.radians(4.0), 0.02, 0.01, [3, 4]

class Groups:
    """The groups of consecutive faces around each vertex, and the spanning trees in which they stay joined."""
    def __init__(self, ce):
        self.around = []
        for v in range(5):
            nxt = {f[(f.index(v) + 1) % len(f)]: (f[f.index(v) - 1], k) for k, f in enumerate(F) if v in f}
            w, seq = next(iter(nxt)), []
            while len(seq) < len(nxt):
                w2, k = nxt[w]; seq.append((w, k)); w = w2
            self.around.append(seq)                           # (the other end of the edge before it, face)
        ix = {tuple(sorted(e)): i for i, e in enumerate(ce.edges)}
        cut = np.array([[e in t for e in range(len(ce.edges))] for t in ce.trees])
        self.g, rows = [], []
        for v, seq in enumerate(self.around):
            n = len(seq)
            for i in range(n):
                for m in range(2, n + 1):
                    inner = [ix[tuple(sorted((v, seq[(i + j) % n][0])))] for j in range(1, m)]
                    self.g.append((v, [seq[(i + j) % n][1] for j in range(m)])); rows.append(~cut[:, inner].any(1))
        self.joined = np.array(rows)
        C = [(f[i], f[(i + 1) % len(f)], f[i - 1], k) for k, f in enumerate(F) for i in range(len(f))]
        self.cv, self.cn, self.cp = (np.array([c[j] for c in C]) for j in range(3)); self.base = np.array([c[3] == 0 for c in C])
        self.M = np.array([[c[0] == v and c[3] in fs for c in C] for v, fs in self.g], float)
        self.Mv = np.array([[c[0] == v for c in C] for v in range(5)], float)
    def sums(self, V):
        a, b = V[self.cn] - V[self.cv], V[self.cp] - V[self.cv]
        t = np.arccos(np.clip((a * b).sum(1) / np.sqrt((a * a).sum(1) * (b * b).sum(1)), -1, 1))
        s = sum(V[i, 0] * V[(i + 1) % 4, 1] - V[i, 1] * V[(i + 1) % 4, 0] for i in range(4))
        t = np.where(self.base & ((a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]) * s > 0), 2 * math.pi - t, t)   # reflex angles
        return self.M @ t, self.Mv @ t

def worker(a):
    seed, seconds = a
    rng = np.random.default_rng(seed); ob = Objective("QP", MARGIN, EMB); ce = ob.ce; G = Groups(ce)
    build = TYPES["QP"]["build"]; t0 = time.time(); st = dict(runs=0, hits=0, shapes=0, failA=0)
    with open(os.path.join(OUT, f"q_{seed}.jsonl"), "w") as fp:
        while time.time() - t0 < seconds:
            tries, sc = [], float(rng.choice([1.0, 2.0, 4.0]))
            while True:
                x0 = rng.uniform(-sc, sc, 7)
                if ob(x0)[1] is not None: break
                tries.append(x0.tolist())
            trace, best, cnt = [], [np.inf], [0]
            goal, stage = math.radians(rng.uniform(5, 20)), ['A']     # stage A widens up to 360 degrees + goal
            def f(x):
                cnt[0] += 1; V = build(x)
                if not np.all(np.isfinite(V)): return 1e6, None
                rc, s, emb, curv = ce.evaluate(V)
                if rc != 0 or emb < EMB: return 1e3 + 1e2 * (EMB - max(emb, -1.0)), None
                S, tot = G.sums(V); assert np.abs(2 * math.pi - tot - curv).max() < 1e-6
                lack = float(np.maximum(0.0, curv[N] + (goal if stage[0] == 'A' else NEG)).sum())
                if stage[0] == 'A' and lack == 0: J, out, info = 0.0, s.copy(), dict(st='A')
                elif lack > 0: J, out, info = 5e2 + 1e2 * lack, None, dict(st="A")
                else:
                    ex = G.joined[S > 2 * math.pi + NEG].any(0); st["shapes"] += 1
                    assert (s[ex] > 0).all()
                    rest = s[~ex]; J = float(np.maximum(0.0, MARGIN - rest).sum()); out = s.copy()
                    info = dict(st="B", ex=int(ex.sum()), free=int((s <= 1e-9).sum()))
                if J < best[0]: best[0] = J; trace.append(dict(e=cnt[0], J=J, x=list(map(float, x)), **info))
                return J, out
            f(x0); (J, x, s), _ = cmaes(f, x0, float(rng.choice([0.05, 0.2, 0.5])), max_evals=5000, rng=rng)
            if s is None: st["failA"] += 1; continue
            stage[0] = 'B'; best[0] = np.inf; sg = float(rng.choice([0.05, 0.2, 0.5])); f(x)
            (J, x, s), _ = cmaes(f, x, sg, max_evals=30000, rng=rng); ev = cnt[0]
            st["runs"] += 1
            if s is not None and J <= 0:
                assert (ce.evaluate(build(x))[1] > 0).all(); st["hits"] += 1
                fp.write(json.dumps(dict(seed=seed, tries=tries, sigma0=sg, evals=ev, trace=trace)) + "\n"); fp.flush()
    return st

if __name__ == "__main__":
    n, sec = int(sys.argv[1]), float(sys.argv[2])
    seed0 = int(sys.argv[3]) if len(sys.argv) > 3 else int(time.time()) % 100000 * 100
    with Pool(n) as pool: r = pool.map(worker, [(seed0 + i, sec) for i in range(n)])
    print({k: sum(a[k] for a in r) for k in r[0]})
