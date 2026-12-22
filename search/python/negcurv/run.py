"""For the polyhedral graphs of CF7, T7, AT10 and ATS11, fix the set N of vertices to be made of negative curvature, and search for a shape all of whose edge unfoldings overlap (the procedure of Section 3 of the paper).

The procedure (Algorithm 1 of the paper; for Q see q_search.py):
  1. Remove the edge unfoldings that cut only one edge at some vertex of N (once, at the start).
  2. From a round shape (vertices placed on a sphere and moved at random; shapes where faces intersect are discarded), move it until the vertices of N have negative curvature (stage A).
     The condition on the faces (convex faces for CF7, acute faces for AT10, acute faces and a stacked polyhedron for ATS11) is also satisfied here.
  3. For each shape, compute the angles, and remove the edge unfoldings in which some faces around a vertex that stay joined (not cut apart) have an angle sum above 360 degrees.
     Make J = sum max(0, 0.02 - depth of overlap) over the rest small with CMA-ES (stage B; the curvature of N and the condition on the faces are constraints that may not be broken).
  4. Half of the runs take one of the best shapes so far (the top 12, counting shapes from the same start once), move it a little, and do stage B again.
The removed edge unfoldings are also unfolded and asserted to overlap (depth > 0); for AT10 and ATS11, which are heavy, once every 200 shapes. Measured in floating point only; this is not a proof.

Usage: python3 python/negcurv/run.py test
       python3 python/negcurv/run.py run <seconds> <group> [<group> ...]     a group is "processes:name[=hits],name[=hits],...";
                                                                             when a name has that many hits, the processes move to the next name. Example: 2:CF7=20,AT10
        python3 python/negcurv/run.py summ
Output: runs/negcurv/<name>_<seed>.jsonl (each run, with its intermediate shapes), <name>_<seed>.idx (the list used to continue from earlier runs)

ATS11 (11 vertices, 18 faces: a hexagonal pyramid with spikes on 4 of its side faces) is searched in the same way as AT10, with one more constraint that may not
be broken: the 8 tetrahedra given by the graph all point outwards (least height / diameter at least HMIN) and do not enter each other (Stack in python/acute/lr_stacked.py).
Also, for ATS11 only, the value given to a shape that breaks a constraint is raised by twice the number T of edge unfoldings to be checked (self.pen):
T = 13,047 is large, and J exceeds 500, the least value of such a shape, so a shape that breaks a constraint would count as better otherwise.
For CF7, T7 and AT10, self.pen = 0.
"""
import glob
import json
import math
import os
import sys
import time

import numpy as np

PY = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, PY)
sys.path.insert(0, os.path.join(PY, "acute"))
import search_cf  # noqa: E402
from ceval import CEvaluator  # noqa: E402
import lr_eval  # noqa: E402
from lr_search_n import LRObj  # noqa: E402
from paths import EXAMPLES, GRAPHS, runs  # noqa: E402
from reduced_search import Reduced, leaves  # noqa: E402
from search import cmaes  # noqa: E402
from search_acute import build as build_gauge, gauge, tutte_sphere  # noqa: E402
from unfold import orient_faces  # noqa: E402

# The upper bound on the angles of acute faces (degrees); it can be changed with the environment variable NEGCURV_AMAX
MARGIN, EMB, THR, AMAX = 0.02, 0.01, math.radians(2.0), math.radians(float(os.environ.get("NEGCURV_AMAX", "89.5")))
HMIN = 0.003                 # ATS11: the lower bound on the least height / diameter of a tetrahedron (so that its orientation survives the rounding to integers)
CASES = {"CF7": dict(kind="convex", evals=20000, sigma=[0.05, 0.2, 0.5]),
         "T7": dict(kind="triangle", evals=12000, sigma=[0.05, 0.2, 0.5]),
         "AT10": dict(kind="acute", evals=4000, sigma=[0.01, 0.03, 0.08]),
         "ATS11": dict(kind="acute", evals=4000, sigma=[0.01, 0.03, 0.08], stacked=True)}
OUT = runs("negcurv")


class Case:
    """One polyhedral graph and N. kind is the condition on the faces: convex (convex faces), triangle (triangles), acute (acute triangles)."""

    def __init__(self, name=None, kind=None, faces=None, N=None):
        if name:
            c, g = CASES[name], json.load(open(GRAPHS))[name]
            self.V0 = np.array(json.load(open(os.path.join(EXAMPLES, name + ".json")))["vertices"], float)
            kind, faces, N, self.evals, self.sigma = c["kind"], g["faces"], g["N"], c["evals"], c["sigma"]
        else:
            self.evals, self.sigma = dict(convex=20000, triangle=12000, acute=4000)[kind], [0.01, 0.03, 0.08] if kind == "acute" else [0.05, 0.2, 0.5]
        self.kind, self.N = kind, list(N)
        self.F = [list(map(int, f)) for f in orient_faces(faces)]
        self.n = n = 1 + max(max(f) for f in self.F)
        self.stack, self.pen = None, 0.0
        if name and CASES[name].get("stacked"):
            from lr_stacked import Stack                        # finds the tetrahedra from the graph, and measures how far a shape is from being stacked
            self.stack = Stack(n, self.F)
        if kind == "acute":
            deg = np.bincount(np.array(self.F).ravel(), minlength=n)
            assert all(deg[v] >= 5 for v in self.N)             # with acute faces, a vertex of negative curvature has degree 5 or more
            self.ev = LRObj(self.F, n, [v for v in range(n) if v not in self.N], MARGIN, EMB, 89.5).ev
            edges, trees = [tuple(e) for e in self.ev.E], self.ev.trees
            self.full = None
            self.build = lambda x: build_gauge(x, n)
        else:
            if kind == "convex":
                self.cf = search_cf.CFObj(self.F, n, MARGIN, EMB, search_cf.vertex_order(self.F, n, np.random.default_rng(0)))
                self.full, self.build = self.cf.ce, self.cf.build
            else:
                self.full, self.build = CEvaluator(self.F, n), lambda x: build_gauge(x, n)
            self.keep = [i for i, l in enumerate(leaves(self.full)) if not l & set(self.N)]
            self.ev = Reduced(self.full, self.keep)
            edges, trees = [tuple(e) for e in self.ev.edges], [sorted(t) for t in self.ev.trees]
        self.T, self.calls = len(trees), 0
        if self.stack is not None:
            self.pen = 2.0 * self.T                             # makes the value of a shape that breaks a constraint larger than any J
        cut = np.zeros((self.T, len(edges)), bool)
        for i, t in enumerate(trees):
            cut[i, np.asarray(t, int)] = True
        # the groups of consecutive faces around each vertex (2 or more), and the edge unfoldings in which they stay joined
        ix = {tuple(sorted(e)): i for i, e in enumerate(edges)}
        C = [(f[i], f[(i + 1) % len(f)], f[i - 1], k) for k, f in enumerate(self.F) for i in range(len(f))]
        self.cv, self.cn, self.cp = (np.array([q[j] for q in C]) for j in range(3))
        at = {(q[0], q[3]): i for i, q in enumerate(C)}
        rows, joined = [], []
        for v in range(n):
            nxt = {f[(f.index(v) + 1) % len(f)]: (f[f.index(v) - 1], k) for k, f in enumerate(self.F) if v in f}
            w, seq = next(iter(nxt)), []
            while len(seq) < len(nxt):
                w2, k = nxt[w]
                seq.append((w, k))
                w = w2
            g = len(seq)
            for i in range(g):
                for m in range(2, g + 1):
                    r = np.zeros(len(C))
                    r[[at[v, seq[(i + j) % g][1]] for j in range(m)]] = 1
                    rows.append(r)
                    joined.append(~cut[:, [ix[tuple(sorted((v, seq[(i + j) % g][0])))] for j in range(1, m)]].any(1))
        self.M, self.joined = np.array(rows), np.array(joined)
        self.Mv = np.array([[q[0] == v for q in C] for v in range(n)], float)

    def angles(self, V):
        a, b = V[self.cn] - V[self.cv], V[self.cp] - V[self.cv]
        return np.arccos(np.clip((a * b).sum(1) / np.sqrt((a * a).sum(1) * (b * b).sum(1) + 1e-300), -1, 1))

    def value(self, V, neg=THR, only_angles=False):
        """(J, depths of overlap, the edge unfoldings removed by the angle sums). A shape that breaks a constraint gives (a large value, None, None). neg is the lower bound on the excess of the angle sums of N over 360 degrees."""
        if V is None or not np.all(np.isfinite(V)):
            return 1e6, None, None
        if self.kind == "convex":
            cm = self.cf.convex_margin(V)
            if cm < 0:
                return 2e4 - 1e2 * cm, None, None
        if self.kind == "acute" or only_angles:
            rc, emb = self.ev.embed(V)[:2] if self.kind == "acute" else self.full.evaluate(V)[::2]
        else:
            rc, s, emb, _ = self.ev.evaluate(V)
        if rc != 0 or emb < EMB:
            return self.pen + 1e4 + 1e2 * (EMB - max(emb, -1.0)), None, None
        t = self.angles(V)
        over = float(np.maximum(0.0, t - AMAX).sum()) if self.kind == "acute" else 0.0
        lack = float(np.maximum(0.0, 2 * math.pi + neg - (self.Mv @ t)[self.N]).sum())
        sv = self.stack.measure(V, HMIN)[0] if self.stack is not None else 0.0     # how far from being stacked (ATS11 only)
        if over > 0 or lack > 0 or sv > 0:
            return self.pen + 5e2 + 1e3 * over + 1e2 * lack + 1e3 * sv, None, None
        if only_angles:
            return 0.0, True, None
        ex = self.joined[self.M @ t > 2 * math.pi + THR].any(0)
        self.calls += 1
        if self.kind == "acute":
            if self.calls % 200:
                s = np.ones(self.T)                             # the removed ones are not unfolded (their depth is set to 1)
                s[~ex] = self.open(V, np.nonzero(~ex)[0])
            else:
                s = self.ev.evaluate(V, stop=MARGIN)            # once every 200 times, the removed ones are unfolded too, to check them
        assert (s[ex] > 0).all()                                # the removed edge unfoldings always overlap
        return float(np.maximum(0.0, MARGIN - s[~ex]).sum()), s.copy(), ex

    def open(self, V, which):
        """AT10 and ATS11: unfold only the edge unfoldings with the numbers which, and return their depths of overlap."""
        ev, sc = self.ev, np.zeros(len(which))
        trees = np.ascontiguousarray(ev.trees[which])
        V = np.ascontiguousarray(V, dtype=float).ravel()
        if len(which):
            assert lr_eval._lib.lr_evaluate(
                ev.n, ev.m, V.ctypes.data_as(lr_eval._D), ev.F.ctypes.data_as(lr_eval._I), len(ev.E), ev.edge_uv.ctypes.data_as(lr_eval._I),
                len(which), trees.ctypes.data_as(lr_eval._U), 1e-9, 1, MARGIN, sc.ctypes.data_as(lr_eval._D)) >= 0
        return sc

    def start(self, rng):
        """A round shape. Shapes where faces intersect are discarded."""
        while True:
            if self.kind == "convex":
                x = search_cf.sphere_embedding(self.F, self.n, rng, 1500).ravel()
                xs = [x + rng.normal(0, rng.choice([0.02, 0.1, 0.2]), x.shape)]
            else:
                V = tutte_sphere(np.array(self.F), self.n, int(rng.integers(len(self.F))), float(rng.choice([0.6, 1.0, 1.6])))
                V = V + rng.normal(0, rng.choice([0.02, 0.1, 0.2]), V.shape)
                xs = [gauge(V), gauge(V * np.array([1, 1, -1]))]
            for x in xs:
                if self.value(self.build(x), -10.0, True)[0] < self.pen + 1e4:
                    return x


def index(name):
    out = []
    for f in glob.glob(os.path.join(OUT, f"{name}_*.idx")):
        for line in open(f):
            try:
                out.append(json.loads(line))
            except json.JSONDecodeError:
                pass
    return out


def thin(tr, m=160):
    if len(tr) <= m:
        return tr
    return [tr[i] for i in sorted(set(np.linspace(0, len(tr) - 1, m).round().astype(int).tolist()))]


def worker(a):
    plan, seed, t_end = a
    rng = np.random.default_rng(seed)
    k = 0
    for name, limit in plan:
        P = Case(name)
        while time.time() < t_end:
            idx = index(name)
            if limit and sum(r["nonover"] == 0 for r in idx) >= limit:
                break
            best = {}
            for r in idx:
                q = tuple(r["root"])
                if r["nonover"] > 0 and (q not in best or (r["nonover"], r["J"]) < (best[q]["nonover"], best[q]["J"])):
                    best[q] = r
            top = sorted(best.values(), key=lambda r: (r["nonover"], r["J"]))[:12]
            tr, low, cnt, t0 = [], [np.inf], [0], time.time()

            def f(x, stage="B", goal=THR):
                cnt[0] += 1
                J, s, ex = P.value(P.build(x), goal, stage == "A")
                if J < low[0]:
                    low[0] = J
                    r = dict(e=cnt[0], st=stage, J=round(J, 6), x=np.round(x, 7).tolist())
                    if stage == "B" and s is not None:
                        r.update(free=int((s <= 1e-9).sum()), ex=int(ex.sum()))
                    tr.append(r)
                return J, (s if s is not None else None)

            parent, A = None, []
            if top and rng.random() < 0.5:
                w = 1.0 / np.arange(1, len(top) + 1)
                src = top[rng.choice(len(top), p=w / w.sum())]
                x0 = np.array(src["x"])
                x1 = x0 + rng.normal(0, 0.002, x0.shape)
                x = x1 if P.value(P.build(x1))[1] is not None else x0
                parent, root, sg = src["id"], src["root"], float(rng.choice([0.003, 0.01, 0.03]))
            else:
                x0, goal = P.start(rng), math.radians(rng.uniform(5, 40))
                f(x0, "A", goal)
                (J, x, s), _ = cmaes(lambda y: f(y, "A", goal), x0, float(rng.choice([0.03, 0.1, 0.3])), max_evals=40000, rng=rng)
                if s is None:
                    continue
                A, root, sg = thin(tr, 40), [seed, k], float(rng.choice(P.sigma))
                tr, low[0] = [], np.inf
            f(x)
            (J, x, s), _ = cmaes(f, x, sg, max_evals=P.evals, rng=rng)
            if s is None:
                continue
            last = tr[-1]
            rec = dict(id=[seed, k], root=root, parent=parent, J=last["J"], nonover=last["free"], ex=last["ex"], evals=cnt[0],
                       sec=round(time.time() - t0, 1), x=last["x"])
            with open(os.path.join(OUT, f"{name}_{seed}.jsonl"), "a") as fp:
                fp.write(json.dumps(dict(rec, A=A, B=thin(tr))) + "\n")
            with open(os.path.join(OUT, f"{name}_{seed}.idx"), "a") as fp:
                fp.write(json.dumps(rec) + "\n")
            k += 1


def test():
    # at the coordinates of polyhedra/: (edge unfoldings, left after the first removal, left after the removal by the angle sums)
    want = {"CF7": (585, 163, 0), "T7": (1488, 382, 14), "AT10": (131976, 6696, 746), "ATS11": (495360, 13047, 716)}
    for name in CASES:
        P, rng = Case(name), np.random.default_rng(1)
        t = P.angles(P.V0)
        ex = P.joined[P.M @ t > 2 * math.pi].any(0)
        s = P.ev.evaluate(P.V0) if P.kind == "acute" else P.ev.evaluate(P.V0)[1]
        assert (P.T, int((~ex).sum())) == want[name][1:] and (s > 0).all(), (P.T, int((~ex).sum()), int((s <= 0).sum()))
        done, t0 = 0, time.time()
        while done < 30:                                        # on shapes with N made of negative curvature: whether the removed ones overlap, and the speed
            x = P.start(rng)
            (J, x, s), _ = cmaes(lambda y: P.value(P.build(y), math.radians(10), True)[:2], x, 0.1, max_evals=40000, rng=rng)
            if s is None:
                continue
            V = P.build(x)
            J, s, ex = P.value(V)
            if P.kind == "acute":
                a = P.ev.evaluate(V, stop=MARGIN)
                # the depth is not measured beyond the margin MARGIN, so compare after cutting at MARGIN
                assert np.array_equal(np.minimum(a[~ex], MARGIN), np.minimum(P.open(V, np.nonzero(~ex)[0]), MARGIN)) and (a[ex] > 0).all()
            if P.full is not None:
                a = P.full.evaluate(V)[1]
                assert np.array_equal(a[P.keep], s) and (np.delete(a, P.keep) > 0).all()
            done += 1
        t1 = time.time()
        for _ in range(200):
            P.value(V)
        print(f"{name}: 0 without overlap at the coordinates of polyhedra/, {want[name][2]} / {P.T} left after the removals. Checked on 30 shapes ({t1 - t0:.1f} s). {(time.time() - t1) * 5:.2f} ms per shape", flush=True)


def summ():
    for name in CASES:
        R = index(name)
        if not R:
            continue
        best = {}
        for r in R:
            q = tuple(r["root"])
            if q not in best or (r["nonover"], r["J"]) < (best[q]["nonover"], best[q]["J"]):
                best[q] = r
        low = sorted((r["nonover"], r["J"]) for r in best.values())
        hit = [r for r in R if r["nonover"] == 0]
        print(f"{name}: {len(R)} runs ({len(best)} starting shapes), {len(hit)} runs with 0 (J = 0 in {sum(r['J'] <= 0 for r in hit)}, from {len({tuple(r['root']) for r in hit})} starting shapes), "
              f"least per starting shape {[a for a, _ in low[:12]]}")


if __name__ == "__main__":
    if sys.argv[1] == "test":
        test()
    elif sys.argv[1] == "summ":
        summ()
    else:
        from multiprocessing import Pool
        jobs, t_end, seed0 = [], time.time() + float(sys.argv[2]), int(time.time()) % 100000 * 100
        for g in sys.argv[3:]:
            m, names = g.split(":")
            plan = [(q.split("=")[0], int(q.split("=")[1]) if "=" in q else 0) for q in names.split(",")]
            assert all(q in CASES for q, _ in plan)
            jobs += [plan] * int(m)
        with Pool(len(jobs)) as pool:
            pool.map(worker, [(p, seed0 + i, t_end) for i, p in enumerate(jobs)], chunksize=1)
        summ()
