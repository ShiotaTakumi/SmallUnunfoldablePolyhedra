"""Round a shape of T7 from run.py all of whose edge unfoldings overlap (J = 0, every overlap at least 0.02 deep) to small integer coordinates.

Turn it at random, scale it so that the largest absolute value of a coordinate is K, and round. Accepted if all edge unfoldings (1,488) overlap, no two faces intersect,
and the angle sums of N still exceed 360 degrees. The least K is looked for. Checked in floating point only; the exact check is check.py.
It also works for AT10 (and then checks the acute angles too).

Usage: python3 python/negcurv/round_small.py T7 40      (reads runs/negcurv/T7_*.jsonl; about 2 minutes)
"""
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import pick_run as PR
from run import Case
from ceval import CEvaluator
name = sys.argv[1]; KMAX = int(sys.argv[2])
R = PR.load(name); hits = [r for r in R.values() if r["nonover"] == 0 and r["J"] == 0]
P = Case(name); full = P.full if P.full is not None else CEvaluator(P.F, P.n)
rng = np.random.default_rng(1)
def ok(W):
    rc, s, emb, _ = full.evaluate(W.astype(float))
    if rc != 0 or emb <= 0 or s.min() <= 0: return False
    t = P.angles(W.astype(float)); sums = P.Mv @ t
    if any(sums[v] <= 2 * math.pi for v in P.N): return False
    if P.kind == "acute" and t.max() >= math.pi / 2: return False
    return True
best = None
for r in hits:
    V = P.build(np.array(r["x"])); V = V - V.mean(0)
    for it in range(400):
        Qm, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        W0 = V @ Qm; W0 = W0 / np.abs(W0).max()
        for K in range(3, KMAX + 1):
            if best and K >= best[0]: break
            W = np.round(W0 * K + rng.uniform(-0.5, 0.5, 3) * 0).astype(int)
            if ok(W): best = (K, r["id"], W.tolist()); print("K", K, r["id"], flush=True); break
print(len(hits), "hits; best", best)
