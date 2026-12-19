"""From the shapes of q_search.py that reached 0, make the least depth of overlap larger (as maxmin of qp_refine.py), round to integers, and look for where it becomes the Q of the paper.

Usage: python3 python/negcurv/q_integerize.py <processes>
Output: runs/negcurv/q_integer.json (the runs that gave Q: the record rec of the search, and the polished intermediate shapes trace)
"""
import glob, json, os, sys
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from paths import EXAMPLES, runs  # noqa: E402
from qp_refine import obj_maxmin, ce
from search import TYPES, cmaes
build = TYPES["QP"]["build"]
Q = np.array(json.load(open(os.path.join(EXAMPLES, "Q.json")))["vertices"], int)
perms = [p for p in [[(s * i + k) % 4 for i in range(4)] + [4] for s in (1, -1) for k in range(4)] if p[3] == 3]   # d stays d
def D(V): return ((V[:, None] - V[None]) ** 2).sum(-1)
keys = {D(Q[p]).tobytes(): p for p in perms}
TH = np.linspace(0, 2 * np.pi, 720, endpoint=False); KS = np.arange(6.0, 8.6, 0.1)
C_, S_ = np.cos(TH), np.sin(TH)
TARGET = []                                                   # Q moved by the symmetries of the lattice, and with a and c exchanged
for p in perms:
    inv = np.argsort(p); B = (Q - Q[3])
    for a in (1, -1):
        for b in (1, -1):
            for e in (1, -1):
                for q in ([0, 1, 2], [1, 0, 2]): TARGET.append((p, (B[:, q] * [a, b, e])[p]))
def rounds(x):
    V = build(np.array(x)); V = V - V[3]
    W = np.empty((len(TH), 5, 3)); W[:, :, 0] = np.outer(C_, V[:, 0]) - np.outer(S_, V[:, 1]); W[:, :, 1] = np.outer(S_, V[:, 0]) + np.outer(C_, V[:, 1]); W[:, :, 2] = V[:, 2]
    W = W / np.abs(W).max((1, 2))[:, None, None]; R = np.round(W[:, None] * KS[None, :, None, None]).astype(int)
    for p, T in TARGET:
        h = np.argwhere((R == T).all((2, 3)))
        if len(h): i, j = h[len(h) // 2]; return float(TH[i]), float(KS[j]), p
def job(a):
    fn, i, rec, sd = a; rng = np.random.default_rng(sd); tr, best, cnt = [], [np.inf], [0]
    def f(x):
        cnt[0] += 1; J, s = obj_maxmin(build(x), 0.015)
        if J < best[0] and s is not None: best[0] = J; tr.append(dict(e=cnt[0], J=J, x=list(map(float, x))))
        return J, s
    x0 = np.array(rec["trace"][-1]["x"]); f(x0); cmaes(f, x0, [0.01, 0.03, 0.06][sd % 3], max_evals=15000, rng=rng)
    for j, t in enumerate(tr):
        if t["J"] < 0:
            r = rounds(t["x"])
            if r: return dict(file=fn, i=i, sd=sd, j=j, hit=r, rec=rec, trace=tr[:j + 1], depth=-t["J"])
    return dict(file=fn, i=i, sd=sd, j=None, depth=-best[0])
if __name__ == "__main__":
    J = [(os.path.basename(f), i, json.loads(l), sd) for f in sorted(glob.glob(os.path.join(runs("negcurv"), "q_*.jsonl"))) for i, l in enumerate(open(f)) for sd in range(6, 24)]
    with Pool(int(sys.argv[1])) as pool: r = pool.map(job, J, chunksize=1)
    json.dump([x for x in r if x["j"] is not None], open(os.path.join(runs("negcurv"), "q_integer.json"), "w"))
    L = {(f, i): rec for f, i, rec, _ in J}
    for x in r:
        rec = L[x["file"], x["i"]]; B = [t for t in rec["trace"] if t["st"] == "B"]
        if x["j"] is None: continue
        print(x["file"], x["i"], "sd", x["sd"], "gives Q at", x["j"], "depth %.4f" % x["depth"], "| random shape", len(rec["tries"]) + 1, "A", len(rec["trace"]) - len(B), "B", len(B), "evals", rec["evals"], "first without overlap / removable", B[0]["free"], B[0]["ex"])
