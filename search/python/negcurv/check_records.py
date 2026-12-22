"""Check the records of the search in records/ (floating point, with the evaluators of the search; not a proof).

  Q: q_run.json is the run of q_search.py from which the Q of polyhedra/ was obtained. The last shape of
     its stage B has all 45 edge unfoldings overlapping. The polished shape (its trace, made by
     q_integerize.py), turned about the z-axis and scaled, rounds to the coordinates of polyhedra/Q.json,
     up to a symmetry of the integer lattice and the exchange of a and c (hit records the rotation, the
     scale and the order found when the run was made).
  CF7, T7, AT10, ATS11: <name>_run.json is a run of run.py that reached a shape all of whose edge unfoldings
     overlap (with all the runs it continued from). The last shape of each is unfolded again, all
     edge unfoldings including those removed at the start, and none may be without overlap.
     small_integer.json (CF7, T7), AT10_round.json and ATS11_round.json hold the integer coordinates
     obtained by rounding a run that reached such a shape (its id is in from_run; for ATS11 it is the
     recorded run, for the others another run of the same search); they must be the coordinates of
     polyhedra/. For ATS11, the last shape must also be stacked.

Usage: python3 search/python/negcurv/check_records.py
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from paths import EXAMPLES, RESULTS  # noqa: E402


def check_q():
    import q_integerize as QI
    from search import Objective
    q = json.load(open(os.path.join(RESULTS, "q_run.json")))
    last_b = [t for t in q["rec"]["trace"] if t.get("st") == "B"][-1]
    ce = Objective("QP", 0.02, 0.01).ce
    s = ce.evaluate(QI.build(np.array(last_b["x"])))[1]
    hit = QI.rounds(q["trace"][-1]["x"])          # a rotation and a scale at which it rounds to Q, or None
    same = hit is not None
    found = f" (turned by {math.degrees(hit[0]):.2f} degrees, largest coordinate {hit[1]:.1f}; recorded: " \
            f"{math.degrees(q['hit'][0]):.2f} degrees, {q['hit'][1]:.1f})" if hit else ""
    print(f"Q: last shape of stage B: {int((s <= 1e-9).sum())} of {len(s)} edge unfoldings without overlap "
          f"(shallowest overlap {s.min():.4f}); the polished shape rounds to polyhedra/Q.json: {same}{found}")
    return (s > 1e-9).all() and same


def check_run(name):
    import pick_run as PR
    from run import Case
    d = json.load(open(os.path.join(RESULTS, f"{name}_run.json")))
    P = Case(name)
    V = np.array(d["B"][-1]["V"], float)
    if P.kind == "convex":
        V = P.build(V.ravel())    # the record keeps 7 digits: make the quadrilaterals exactly planar again
    bad, total, depth = PR.all_overlap(P, V)
    if P.stack is not None and P.stack.measure(V, 0.0)[0] > 0:
        print(f"{name}: the last shape is not stacked")
        return False
    ints = (json.load(open(os.path.join(RESULTS, name + "_round.json"))) if P.kind == "acute"
            else json.load(open(os.path.join(RESULTS, "small_integer.json")))[name])
    same = ints["vertices"] == json.load(open(os.path.join(EXAMPLES, name + ".json")))["vertices"]
    print(f"{name}: last shape of {d['ids'][-1]} ({len(d['ids'])} runs, {d['evals']} evaluations): {bad} of {total} edge "
          f"unfoldings without overlap (shallowest overlap {depth:.4f}); the coordinates rounded from run "
          f"{ints['from_run']} are those of polyhedra/{name}.json: {same}")
    return bad == 0 and same


if __name__ == "__main__":
    ok = [check_q()] + [check_run(n) for n in ("CF7", "T7", "AT10", "ATS11")]
    print("all records check" if all(ok) else "a record does not check")
    sys.exit(0 if all(ok) else 1)
