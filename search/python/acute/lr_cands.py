"""List the types with 11 to 19 vertices that have 3 or 4 spikes and all other vertices of degree 5 or more, and count their LR trees (the spanning trees all of whose leaves are spikes).

To make the curvature negative with acute triangles only, a vertex needs degree 5 or more. The spikes are vertices of degree 3 (a vertex added to a face of a triangulation).
  15 to 19 vertices: a spike added to 3 or 4 faces of a triangulation in which every vertex has degree 5 or more (12, 14, 15 or 16 vertices).
                    The bases were found by a search that reduces the lack of degree by flipping edges (mindeg5; not checked to be complete).
  11 to 14 vertices: a spike added to 3 or 4 faces of a triangulation with 7 to 11 vertices (all of them), so that every vertex of the base has degree 5 or more.
                    The base may have vertices of degree 3 or 4 (adding spikes raises the degree). In this range all types are listed.
Isomorphic types are merged. The number of LR trees is lr_count.lrcount_exact (determinants and inclusion-exclusion; exact integers).

Usage: python3 python/acute/lr_cands.py bases                 find the bases (degree 5 or more, 12 to 16 vertices) and put them in runs/acute/mindeg5.json
       python3 python/acute/lr_cands.py count [--procs 24]     list and count the types, and put them in runs/acute/lr_cands.json
       python3 python/acute/lr_cands.py summ                   a summary for each number of vertices
       python3 python/acute/lr_cands.py time [--threads 24]    for each number of vertices, time the listing and the measuring on a type with few LR trees
"""
import argparse
import itertools
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from lr_count import edges_of, lrcount_exact  # noqa: E402
from paths import RUNS  # noqa: E402
from triangulations import canon, flips, start  # noqa: E402

OUT = os.path.join(RUNS, "acute")
BASES = os.path.join(OUT, "mindeg5.json")
CANDS = os.path.join(OUT, "lr_cands.json")


def degrees(F, n):
    d = [0] * n
    for a, b in edges_of(F):
        d[a] += 1
        d[b] += 1
    return d


def lack(F, n):
    """The total lack of degree below 5."""
    return sum(max(0, 5 - x) for x in degrees(F, n))


def mindeg5(n, tries, rng):
    """Find triangulations with n vertices in which every vertex has degree 5 or more (by flips that reduce the lack; isomorphic ones merged; not complete)."""
    found = {}
    for _ in range(tries):
        F = start(n)
        for _ in range(30):                              # start from the bipyramid after random flips
            nb = flips(F)
            F = nb[rng.integers(len(nb))]
        cur = lack(F, n)
        for _ in range(400):
            if cur == 0:
                break
            nb = flips(F)
            G = nb[rng.integers(len(nb))]
            new = lack(G, n)
            if new <= cur or rng.random() < 0.05:
                F, cur = G, new
        if cur == 0:
            found.setdefault(canon(F, n), [list(f) for f in F])
    return list(found.values())


def cmd_bases(tries):
    rng = np.random.default_rng(1)
    out = {}
    for n in range(12, 17):
        t0 = time.time()
        out[str(n)] = mindeg5(n, tries, rng)
        print(f"{n} vertices: {len(out[str(n)])} ({tries} searches, {time.time() - t0:.0f} s)"
              f" degree sequences {[sorted(degrees(F, n), reverse=True) for F in out[str(n)]]}", flush=True)
    os.makedirs(OUT, exist_ok=True)
    json.dump(out, open(BASES, "w"))


def stack(F, n, faces_idx):
    """Add a vertex of degree 3 to each face in faces_idx. Returns (the list of faces, the number of vertices, the added vertices)."""
    S = set(faces_idx)
    G = [tuple(f) for i, f in enumerate(F) if i not in S]
    tips = []
    for i in faces_idx:
        a, b, c = F[i]
        t = n + len(tips)
        tips.append(t)
        G += [(a, b, t), (b, c, t), (c, a, t)]
    return G, n + len(tips), tips


def _types_of_base(args):
    """For one base, k spikes and the first face first, the types that satisfy the conditions, merged by isomorphism (canonical code -> the faces that get spikes)."""
    b, base_id, F, k, family, first = args
    d = degrees(F, b)
    seen = {}
    for rest in itertools.combinations(range(first + 1, len(F)), k - 1):
        S = (first,) + rest
        add = [0] * b
        for i in S:
            for v in F[i]:
                add[v] += 1
        if any(d[v] + add[v] < 5 for v in range(b)):
            continue
        G, n, tips = stack(F, b, S)
        seen.setdefault(canon(G, n), S)
    return (b, base_id, k, family), seen


def _count_type(args):
    """The number of spanning trees and of LR trees of one type."""
    b, base_id, F, k, family, S = args
    G, n, tips = stack(F, b, S)
    return dict(n=n, k=k, family=family, base_n=b, base=base_id, tip_faces=list(S), faces=[list(f) for f in G],
                tips=tips, trees=spanning_trees(G, n), lr=lrcount_exact(G, n, tips))


def spanning_trees(F, n):
    """The number of spanning trees (matrix-tree theorem; an exact integer determinant by fraction-free elimination)."""
    M = [[0] * n for _ in range(n)]
    for a, b in edges_of(F):
        M[a][a] += 1
        M[b][b] += 1
        M[a][b] -= 1
        M[b][a] -= 1
    M = [row[1:] for row in M[1:]]
    k = n - 1
    prev, sign = 1, 1
    for i in range(k - 1):                               # Bareiss elimination (the divisions are always exact)
        if M[i][i] == 0:
            p = next((r for r in range(i + 1, k) if M[r][i] != 0), None)
            if p is None:
                return 0
            M[i], M[p] = M[p], M[i]
            sign = -sign
        for r in range(i + 1, k):
            for c in range(i + 1, k):
                M[r][c] = (M[r][c] * M[i][i] - M[r][i] * M[i][c]) // prev
        prev = M[i][i]
    return sign * M[k - 1][k - 1]


def cmd_count(procs):
    from multiprocessing import Pool
    from search_acute import load_triangulations
    basesF, jobs = {}, []
    for b in range(7, 12):                               # 11 to 14 vertices: the bases are all triangulations
        for i, F in enumerate(load_triangulations(b)):
            basesF[(b, i, "wide")] = [tuple(f) for f in F]
    for b, lst in json.load(open(BASES)).items():        # 15 to 19 vertices: every vertex of the base has degree 5 or more
        for i, F in enumerate(lst):
            basesF[(int(b), i, "mindeg5")] = [tuple(f) for f in F]
    for (b, i, family), F in basesF.items():
        for k in (3, 4):
            if (11 <= b + k <= 14) if family == "wide" else (b + k <= 19):
                jobs += [(b, i, F, k, family, first) for first in range(len(F) - k + 1)]
    jobs.sort(key=lambda j: (-(j[0] + j[3]), j[5]))      # the heavy ones first
    t0 = time.time()
    with Pool(procs) as pool:
        seen = {}
        for i, (key, part) in enumerate(pool.imap_unordered(_types_of_base, jobs, chunksize=4)):
            seen.setdefault(key, {}).update({c: S for c, S in part.items() if c not in seen.get(key, {})})
        types = [(b, i, basesF[(b, i, family)], k, family, S)
                 for (b, i, k, family), d in seen.items() for S in d.values()]
        print(f"{len(types)} types ({time.time() - t0:.0f} s to list them)", flush=True)
        types.sort(key=lambda t: -(t[0] + t[3]))
        rows = []
        for i, r in enumerate(pool.imap_unordered(_count_type, types, chunksize=4)):
            rows.append(r)
            if (i + 1) % 500 == 0 or i + 1 == len(types):
                print(f"  counted {i + 1} / {len(types)} types, {time.time() - t0:.0f} s", flush=True)
    rows.sort(key=lambda r: (r["n"], r["k"], r["lr"], r["base"], r["tip_faces"]))
    json.dump(rows, open(CANDS, "w"))
    cmd_summ()


def cmd_summ():
    rows = json.load(open(CANDS))
    print("vertices, faces | spikes | base | types | spanning trees (least to most) | LR trees (least / median / most) | share of LR trees (in the least type)")
    for n in range(11, 20):
        for k in (3, 4):
            sub = [r for r in rows if r["n"] == n and r["k"] == k]
            if not sub:
                continue
            lr = sorted(r["lr"] for r in sub)
            tr = sorted(r["trees"] for r in sub)
            best = min(sub, key=lambda r: r["lr"])
            fam = "degree 5 or more" if sub[0]["family"] == "mindeg5" else "all triangulations"
            print(f"{n}, {2 * n - 4} | {k} | {n - k} vertices ({fam}) | {len(sub)} | {tr[0]:.3g} to {tr[-1]:.3g} | "
                  f"{lr[0]:,} / {lr[len(lr) // 2]:,} / {lr[-1]:,} | {best['lr'] / best['trees']:.2e}")


def shape(F, n, tips, h=3.0):
    """A shape for timing (the starting star-shaped shape with its spikes pushed outward; neither acute nor of negative curvature)."""
    from search_acute import star_start
    X = star_start(F, n)
    if X is None:
        return None
    X = X.copy()
    for t in tips:
        X[t] *= h
    return X


def cmd_time(threads, cap):
    from lr_eval import LREvaluator
    rows = json.load(open(CANDS))
    print("vertices | spikes | LR trees | listing (s) | all scores, 1 thread (s, us per tree) | "
          f"{threads} threads (s) | the number found by the walk and by inclusion-exclusion")
    for n in range(11, 20):
        for k in (3, 4):
            sub = [r for r in rows if r["n"] == n and r["k"] == k]
            if not sub:
                continue
            r = min(sub, key=lambda r: r["lr"])
            if r["lr"] > cap:
                print(f"{n} | {k} | {r['lr']:,} | more than the cap {cap:,}, not timed")
                continue
            X = shape(r["faces"], n, r["tips"])
            t0 = time.time()
            ev = LREvaluator(r["faces"], n, r["tips"], cap=cap + 1)
            t_list = time.time() - t0
            same = "equal" if ev.T == r["lr"] else f"different ({ev.T:,})"
            if X is None:
                print(f"{n} | {k} | {r['lr']:,} | {t_list:.2f} | no shape could be made | | {same}")
                continue
            t0 = time.time()
            s1 = ev.evaluate(X).copy()
            t1 = time.time() - t0
            ev.threads = threads
            t0 = time.time()
            s2 = ev.evaluate(X)
            t2 = time.time() - t0
            assert np.array_equal(s1, s2)
            print(f"{n} | {k} | {r['lr']:,} | {t_list:.2f} | {t1:.2f} ({1e6 * t1 / max(ev.T, 1):.1f}) | {t2:.2f} | {same}",
                  flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["bases", "count", "summ", "time"])
    ap.add_argument("--tries", type=int, default=300)
    ap.add_argument("--procs", type=int, default=24)
    ap.add_argument("--threads", type=int, default=24)
    ap.add_argument("--cap", type=int, default=3 * 10**7)
    a = ap.parse_args()
    if a.cmd == "bases":
        cmd_bases(a.tries)
    elif a.cmd == "count":
        cmd_count(a.procs)
    elif a.cmd == "summ":
        cmd_summ()
    else:
        cmd_time(a.threads, a.cap)


if __name__ == "__main__":
    main()
