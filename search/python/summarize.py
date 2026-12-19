"""Summarize runs/four_types/*.jsonl (the search over 4 types): for each type, the solution with the fewest edge unfoldings without overlap."""
import glob
import os
import json
import sys
import numpy as np
from search import TYPES, Objective

NAMES = {"QP": "abcdp", "TB": "abcpq", "PP": "abcdep", "AW": "abcdef"}


def load(pattern=None):
    from paths import RUNS
    pattern = pattern or os.path.join(RUNS, "four_types", "*.jsonl")
    recs = []
    for p in glob.glob(pattern):
        for line in open(p):
            try:
                recs.append(json.loads(line))
            except Exception:
                pass
    return recs


def describe(tname, x, margin=0.02):
    obj = Objective(tname, margin=margin)
    V = TYPES[tname]["build"](np.array(x))
    rc, s, emb, curv = obj.ce.evaluate(V)
    nm = NAMES[tname]
    print(f"  embed margin {emb:.4f}  curvature(deg) " +
          " ".join(f"{nm[i]}:{np.degrees(c):.1f}" for i, c in enumerate(curv)))
    for t in np.argsort(s)[:8]:
        cut = obj.ce.trees[t]
        es = " ".join(nm[a] + nm[b] for a, b in (obj.ce.edges[e] for e in sorted(cut)))
        print(f"    score {s[t]:+.4f}  cut {es}")
    return V


if __name__ == "__main__":
    recs = load(sys.argv[1] if len(sys.argv) > 1 else None)
    for tname in TYPES:
        rs = [r for r in recs if r["type"] == tname]
        if not rs:
            continue
        rs.sort(key=lambda r: (r["nonover"], r["J"]))
        hist = {}
        for r in rs:
            hist[r["nonover"]] = hist.get(r["nonover"], 0) + 1
        print(f"{tname}: runs={len(rs)} nonover histogram {dict(sorted(hist.items()))}")
        for r in rs[:2]:
            print(f"  best: nonover={r['nonover']} J={r['J']:.4f} min_score={r['min_score']:.4f}")
            describe(tname, r["x"])
