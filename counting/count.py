"""Count the edge unfoldings without overlap of a polyhedron, by rotational unfolding and a ZDD.

This is the method of Section 2.3 of the paper, and `python3 counting/count.py --all` reproduces
its Table 3 (Q, CF7, T7, AT10 and ATS11). For each polyhedron:

  1. Rotational unfolding. From every face, every simple path of the dual graph is followed depth
     first. Each path partial unfolding is laid out, and whether its two end faces overlap is
     decided exactly (interval arithmetic, and exact arithmetic when the intervals do not decide).
     A path and its reverse must get the same answer; this is checked.
  2. The paths whose end faces overlap are the MOPUs (a path and its reverse count once). For each
     MOPU a witness is found and verified: a rational point strictly inside both end faces.
  3. The number of edge unfoldings is the number of spanning trees (matrix-tree theorem, exact).
  4. The ZDD program spanning_tree_zdd of CountingNonoverlappingUnfoldings (built by `make zdd`)
     builds a ZDD of all spanning trees of the graph of the polyhedron, which are the sets of cut
     edges of the edge unfoldings. By the subsetting method it removes the trees that cut none of
     the hinges of some MOPU, that is, the edge unfoldings in which that MOPU appears. What is left
     is counted: the edge unfoldings without overlap.

Every removed edge unfolding contains a MOPU with a verified witness, so it overlaps. Conversely an
edge unfolding that overlaps contains a path partial unfolding whose end faces overlap (the lemma of
Hirose and of DeSplinter et al.), which is found in step 1. So the count is exact.

Usage:
  python3 counting/count.py --all                      Q, CF7, T7, AT10, ATS11 (Table 3 of the paper)
  python3 counting/count.py polyhedra/X.json [...]     any polyhedra in the format of docs/format.md
Options:
  --zdd PATH       the ZDD program (default: counting/build/spanning_tree_zdd)
  --brute-force    also enumerate all spanning trees in Python and count those without overlap,
                   as a check of the ZDD (slow for AT10 and ATS11)
  --out DIR        where to write the files (default: counting/out)

For each polyhedron it writes <out>/<name>/polyhedron.grh (the edges "u v", one per line, the input
of the ZDD program), mopus.jsonl (each MOPU: its faces, its hinges and its witness), hinge_sets.jsonl
(the hinges of each MOPU, the other input of the ZDD program) and summary.json.
Needs Python 3.8 or later with mpmath.
"""
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

from rotational.judge import judge_end            # noqa: E402
from rotational.polyhedron import Polyhedron      # noqa: E402
from rotational.unfolding import PathUnfolder     # noqa: E402
import trees                                      # noqa: E402

TABLE3 = ["Q", "CF7", "T7", "AT10", "ATS11"]
ZDD = os.path.join(HERE, "build", "spanning_tree_zdd")


def end_overlap_of_all_paths(P):
    """{(f_0, e_1, ..., e_k): whether the end faces overlap} for all simple paths with k >= 1, both directions."""
    status = {}
    for s in range(P.m):
        unf = PathUnfolder(P, s)
        used = [False] * P.m
        used[s] = True
        hinges = []

        def dfs():
            f = unf.faces[-1]
            for e, g in P.adj[f]:
                if used[g]:
                    continue
                used[g] = True
                unf.push(e, g)
                hinges.append(e)
                status[(s,) + tuple(hinges)] = judge_end(unf, want_witness=False).overlap
                dfs()
                hinges.pop()
                unf.pop()
                used[g] = False

        dfs()
    return status


def path_faces(P, key):
    faces = [key[0]]
    for e in key[1:]:
        a, b = P.edge_faces[e]
        faces.append(b if a == faces[-1] else a)
    return faces


def mopus(P, status):
    """The MOPUs, one direction each (the one that starts at the smaller face), with verified witnesses."""
    out = []
    for key, ov in sorted(status.items()):
        faces = path_faces(P, key)
        rkey = (faces[-1],) + tuple(reversed(key[1:]))
        if status[rkey] != ov:
            raise RuntimeError(f"a path and its reverse disagree: {key}")
        if not ov or faces[0] > faces[-1]:
            continue
        unf = PathUnfolder(P, faces[0])
        for e, g in zip(key[1:], faces[1:]):
            unf.push(e, g)
        j = judge_end(unf, want_witness=True)
        if not j.overlap:
            raise RuntimeError(f"the end faces of {key} no longer overlap")
        al, be = j.point
        out.append({"faces": faces, "hinges": list(key[1:]),
                    "witness": {"alpha_beta": [str(al), str(be)],
                                "point": [str(x) for x in unf.to_3d(al, be)],
                                "triangles": [list(j.tri_a), list(j.tri_b)]}})
    return out


def run_zdd(zdd, grh, sets):
    p = subprocess.run([zdd, grh, sets], capture_output=True, text=True, check=True)
    d = json.loads(p.stdout[p.stdout.index("{"):])
    return int(d["phase4"]["spanning_tree_count"]), int(d["phase5"]["non_overlapping_count"])


def count_one(path, zdd, brute, out_root):
    with open(path, encoding="utf-8") as fh:
        name = json.load(fh).get("name") or os.path.splitext(os.path.basename(path))[0]
    P = Polyhedron.load(path)
    if not P.planar:
        raise SystemExit(f"{name}: a face is not exactly planar")
    t0 = time.time()
    status = end_overlap_of_all_paths(P)
    found = mopus(P, status)
    secs = time.time() - t0
    out_dir = os.path.join(out_root, name)
    os.makedirs(out_dir, exist_ok=True)
    grh = os.path.join(out_dir, "polyhedron.grh")
    with open(grh, "w") as fh:
        for u, v in P.edges:
            fh.write(f"{u} {v}\n")
    with open(os.path.join(out_dir, "mopus.jsonl"), "w") as fh:
        for m in found:
            fh.write(json.dumps(m) + "\n")
    sets = os.path.join(out_dir, "hinge_sets.jsonl")             # the input of the ZDD program
    with open(sets, "w") as fh:
        for m in found:
            fh.write(json.dumps({"edges": m["hinges"]}) + "\n")
    res = {"name": name, "vertices": P.n, "faces": P.m, "edges": P.ne,
           "paths": len(status) // 2, "mopus": len(found), "rotational_unfolding_seconds": round(secs, 1),
           "edge_unfoldings": trees.kirchhoff(P.n, P.edges)}
    if zdd:
        zt, zn = run_zdd(zdd, grh, sets)
        if zt != res["edge_unfoldings"]:
            raise RuntimeError(f"{name}: the ZDD has {zt} spanning trees, the matrix-tree theorem {res['edge_unfoldings']}")
        res["without_overlap"] = zn
    if brute:
        total, good = trees.count_without_overlap(P.n, P.edges, [m["hinges"] for m in found])
        if total != res["edge_unfoldings"]:
            raise RuntimeError(f"{name}: {total} spanning trees enumerated, {res['edge_unfoldings']} expected")
        res["without_overlap_brute_force"] = good
        if "without_overlap" in res and good != res["without_overlap"]:
            raise RuntimeError(f"{name}: the ZDD and the enumeration disagree")
    with open(os.path.join(out_dir, "summary.json"), "w") as fh:
        json.dump(res, fh, indent=1)
        fh.write("\n")
    return res


def main(argv):
    zdd, brute, out_root, paths = ZDD, False, os.path.join(HERE, "out"), []
    it = iter(argv)
    for a in it:
        if a == "--zdd":
            zdd = next(it)
        elif a == "--brute-force":
            brute = True
        elif a == "--out":
            out_root = next(it)
        elif a == "--all":
            paths += [os.path.join(ROOT, "polyhedra", n + ".json") for n in TABLE3]
        elif a.startswith("-"):
            raise SystemExit(__doc__)
        else:
            paths.append(a)
    if not paths:
        raise SystemExit(__doc__)
    if not os.path.exists(zdd):
        print(f"note: {zdd} not found (run `make zdd`); the edge unfoldings without overlap are not counted",
              file=sys.stderr)
        zdd = None
    rows = []
    for p in paths:
        r = count_one(p, zdd, brute, out_root)
        rows.append(r)
        print(f"{r['name']}: {r['paths']} paths, {r['mopus']} MOPUs ({r['rotational_unfolding_seconds']} s), "
              f"{r['edge_unfoldings']} edge unfoldings, without overlap: {r.get('without_overlap', '-')}"
              + (f" (enumeration: {r['without_overlap_brute_force']})" if brute else ""), flush=True)
    print()
    print(f"{'Polyhedron':<12}{'Edge unfoldings':>17}{'MOPUs':>8}{'Without overlap':>17}")
    for r in rows:
        print(f"{r['name']:<12}{r['edge_unfoldings']:>17,}{r['mopus']:>8,}{str(r.get('without_overlap', '-')):>17}")
    return 0 if all(r.get("without_overlap") == 0 for r in rows) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
