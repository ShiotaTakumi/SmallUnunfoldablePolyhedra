"""Search for polyhedra with convex faces (every face a convex polygon) all of whose edge unfoldings overlap; for types with faces that are not triangles.

Planarity of the faces: the vertices are placed in a fixed order, and each is projected onto the plane of every face that already has 3 placed vertices (so the faces are exactly planar).
Convexity: every interior angle of every face is less than pi - delta (delta = 0.02 rad).
Usage: python3 search_cf.py <n> <type numbers,...|all> <processes> <seconds> [margin] [emb_min]
A type number is an index into the list for n in polyhedra.json (without the triangulations and the types that are always convex when their faces are convex).
"""
import json
import os
import sys
import time
import numpy as np
from ceval import CEvaluator
from search import cmaes
from unfold import interior_angles_2d, newell_normal

from paths import DATA, runs
DELTA = 0.02


def load_polyhedra():
    return json.load(open(os.path.join(DATA, "polyhedra.json")))


def is_pyramid_or_prism(faces, n):
    """Leave out the types that are always convex when their faces are convex (pyramids, the triangular prism)."""
    big = [f for f in faces if len(f) > 3]
    if len(big) == 1 and len(big[0]) == n - 1:
        return True          # pyramid
    if n == 6 and len(faces) == 5:
        return True          # triangular prism
    return False


def sphere_embedding(faces, n, rng, iters=3000):
    """A spring embedding on the sphere (edges attract, all vertices repel), used as a starting point near a convex realization."""
    edges = {tuple(sorted((f[k], f[(k + 1) % len(f)]))) for f in faces for k in range(len(f))}
    X = rng.normal(size=(n, 3))
    X /= np.linalg.norm(X, axis=1, keepdims=True)
    for it in range(iters):
        G = np.zeros_like(X)
        for a, b in edges:
            d = X[a] - X[b]
            G[a] += d
            G[b] -= d
        D = X[:, None, :] - X[None, :, :]
        r3 = (np.linalg.norm(D, axis=2) ** 3 + np.eye(n))
        G -= 0.5 * (D / r3[:, :, None]).sum(1)
        X -= 0.01 * G
        X /= np.linalg.norm(X, axis=1, keepdims=True)
    return X


def vertex_order(faces, n, rng, tries=2000):
    best = None
    for _ in range(tries):
        order = list(rng.permutation(n))
        pos = {v: i for i, v in enumerate(order)}
        cnt = []
        for v in order:
            c = sum(1 for f in faces if len(f) > 3 and v in f and sum(pos[w] < pos[v] for w in f) >= 3)
            cnt.append(c)
        key = (max(cnt), sum(c * c for c in cnt))
        if max(cnt) <= 3 and (best is None or key < best[0]):
            best = (key, order)
    return best[1] if best else None


class CFObj:
    def __init__(self, faces, n, margin, emb_min, order):
        self.faces, self.n, self.margin, self.emb_min = faces, n, margin, emb_min
        self.order = order
        self.ce = CEvaluator(faces, n)

    def build(self, x):
        X = np.asarray(x).reshape(self.n, 3)
        V = np.zeros((self.n, 3))
        placed = []
        for v in self.order:
            N, d = [], []
            for f in self.faces:
                if len(f) > 3 and v in f:
                    pts = [w for w in placed if w in f]
                    if len(pts) >= 3:
                        a, b, c = V[pts[0]], V[pts[1]], V[pts[2]]
                        nn = np.cross(b - a, c - a)
                        nrm = np.linalg.norm(nn)
                        if nrm < 1e-12:
                            return None
                        nn /= nrm
                        N.append(nn)
                        d.append(nn @ a)
            y = X[v].copy()
            if N:
                N, d = np.array(N), np.array(d)
                G = N @ N.T
                if abs(np.linalg.det(G)) < 1e-10:
                    return None
                y = y - N.T @ np.linalg.solve(G, N @ y - d)
            V[v] = y
            placed.append(v)
        V -= V.mean(0)
        s = np.sqrt((V ** 2).sum(1).mean())
        return V / s if s > 1e-12 else None

    def convex_margin(self, V):
        worst = np.inf
        for f in self.faces:
            if len(f) == 3:
                continue
            P = V[f]
            nrm = newell_normal(P)
            e1 = P[1] - P[0]
            e1 /= np.linalg.norm(e1)
            e2 = np.cross(nrm, e1)
            Q = np.stack([(P - P[0]) @ e1, (P - P[0]) @ e2], 1)
            ang = interior_angles_2d(Q)
            # with the opposite orientation (before the mirroring by the sign of the volume) the interior angle is 2 pi - theta, so both are looked at
            m = max(np.pi - DELTA - ang.max(), np.pi - DELTA - (2 * np.pi - ang).max())
            worst = min(worst, m)
        return worst

    def __call__(self, x):
        V = self.build(x)
        if V is None or not np.all(np.isfinite(V)):
            return 1e6, None
        cm = self.convex_margin(V)
        if cm < 0:
            return 2e3 - 1e2 * cm, None
        rc, s, emb, curv = self.ce.evaluate(V)
        if rc != 0 or emb < self.emb_min:
            return 1e3 + 1e2 * (self.emb_min - max(emb, -1.0)), None
        s = s.copy()
        return float(np.maximum(0.0, self.margin - s).sum()), s


def worker(args):
    n, kinds, seed, seconds, margin, emb_min = args
    polys = load_polyhedra()[str(n)]
    rng = np.random.default_rng(seed)
    objs = {}
    for k in kinds:
        order = vertex_order(polys[k], n, rng)
        if order is not None:
            objs[k] = CFObj(polys[k], n, margin, emb_min, order)
    keys = list(objs)
    out = os.path.join(runs("cf"), f"CF{n}_{seed}.jsonl")
    t0 = time.time()
    with open(out, "a") as fp:
        while time.time() - t0 < seconds and keys:
            k = keys[rng.integers(len(keys))]
            obj = objs[k]
            x0 = None
            for _ in range(20):
                x = sphere_embedding(polys[k], n, rng).ravel()
                x = x + rng.normal(scale=rng.choice([0.0, 0.05, 0.2]), size=x.shape)
                if obj(x)[1] is not None:
                    x0 = x
                    break
            if x0 is None:
                continue
            budget = int(os.environ.get("BUDGET", 0)) or 20000
            (J, xb, s), ev = cmaes(obj, x0, rng.choice([0.05, 0.2, 0.5]), max_evals=budget, rng=rng)
            if s is None:
                continue
            V = obj.build(xb)
            rec = dict(n=n, kind=int(k), seed=seed, J=J, nonover=int((s <= 1e-9).sum()), T=int(len(s)),
                       min_score=float(s.min()), x=list(map(float, xb)), V=V.tolist(), order=list(map(int, obj.order)),
                       faces=polys[k], evals=ev)
            fp.write(json.dumps(rec) + "\n")
            fp.flush()


if __name__ == "__main__":
    from multiprocessing import Pool
    n = int(sys.argv[1])
    polys = load_polyhedra()[str(n)]
    cand = [k for k, f in enumerate(polys) if any(len(x) > 3 for x in f) and not is_pyramid_or_prism(f, n)]
    kinds = cand if sys.argv[2] == "all" else [int(t) for t in sys.argv[2].split(",")]
    print("types:", [(k, len(polys[k]), sorted(len(f) for f in polys[k])) for k in kinds])
    nproc, seconds = int(sys.argv[3]), float(sys.argv[4])
    margin = float(sys.argv[5]) if len(sys.argv) > 5 else 0.02
    emb_min = float(sys.argv[6]) if len(sys.argv) > 6 else 0.01
    base = int(time.time()) % 100000 * 100
    with Pool(nproc) as pool:
        pool.map(worker, [(n, kinds, base + i, seconds, margin, emb_min) for i in range(nproc)])
