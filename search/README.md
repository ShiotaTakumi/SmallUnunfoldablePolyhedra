# The search that found the polyhedra

This folder holds the program with which the coordinates of Q, CF7, T7, AT10 and ATS11 were found
(Section 3 and Algorithm 1 of the [paper](../README.md#paper)), and records of its runs (see
[The records](#the-records)). It is the program as it was run, with its comments translated into
English; the parts of the working repository that it does not use were left out.

Everything here is in floating point and proves nothing. A shape found here is rounded to integer
coordinates, and those are proved by [`check.py`](../check.py) and [`counting/`](../counting/README.md).

## Requirements

- Python 3.8 or later with NumPy.
- A C++17 compiler: the evaluators are in C++ and are called from Python with ctypes.

```bash
make search
```

builds them into `search/cpp/build/`.

## Checking the records

```bash
python3 search/python/negcurv/check_records.py
```

(about 15 seconds) checks, with the evaluators of the search, that

- the last shape of the recorded run for Q has all 45 edge unfoldings overlapping, and its polished
  shape rounds to the coordinates of [`polyhedra/Q.json`](../polyhedra/Q.json);
- the last shapes of the recorded runs for CF7, T7, AT10 and ATS11 have all their edge unfoldings
  (585, 1,488, 131,976 and 495,360, including those removed at the start) overlapping, and that for
  ATS11 is stacked;
- the integer coordinates recorded for CF7, T7, AT10 and ATS11 are those of `polyhedra/`.

```bash
python3 search/python/negcurv/run.py test
```

(about a minute and a half) is the self-test of the search for CF7, T7, AT10 and ATS11: at the coordinates of
`polyhedra/` no edge unfolding is without overlap; and on 30 random shapes whose vertices of `N` have
negative curvature, every edge unfolding removed by the two lemmas below (lines 1 and 6) does overlap.

## Running the search

```bash
python3 search/python/negcurv/q_search.py 8 600
```

searches for Q with 8 processes for 600 seconds, and

```bash
python3 search/python/negcurv/run.py run 600 8:CF7
```

for CF7 (also `T7`, `AT10` and `ATS11`; `8:CF7=20,T7` moves on to T7 after 20 hits). The logs go to
`search/runs/negcurv/` (not kept in the repository). The search uses random numbers, several
processes and a time limit, so a new run does not repeat the recorded ones. When the coordinates of
the paper were found, Q reached a shape all of whose edge unfoldings overlap in 17 of 1,817 runs
(10 processes, 8 minutes), and CF7, T7 and AT10 from 19 of 35, 13 of 219 and 2 of 67 starting
shapes, in about an hour. The coordinates of ATS11 were found later on another machine (Apple M3
Ultra): with 20 processes, 3 of 147 starting shapes reached such a shape within four and a half
minutes.

The shapes found are rounded to integers by `q_integerize.py` (Q), `round_cf7.py` (CF7),
`round_small.py` (T7), `round_at10.py` (AT10) and `round_ats11.py` (ATS11), which read the logs in
`search/runs/negcurv/`.
`pick_run.py` writes the record of one run, with all the runs it continued from, as in `records/`.

## Algorithm 1 of the paper in the program

| Line | What | Where |
|---|---|---|
| 1 | Remove the edge unfoldings that cut only one edge at a vertex of `N` (Bern et al., Lemma 5) | `Case.__init__` in `run.py` (`keep`, with `leaves` of `reduced_search.py`); `Groups` in `q_search.py` |
| 3 | Random starting coordinates; shapes where faces intersect are discarded | `Case.start` in `run.py` (a round shape, moved at random); `worker` in `q_search.py` |
| 4 | Move the coordinates with CMA-ES until every vertex of `N` has negative curvature (stage A) | `worker` in both, with `cmaes` of `search.py` |
| 6 | Remove the edge unfoldings in which faces around a vertex that stay joined have an angle sum above 2π (Lucier, Lemma 4.2.1) | `Case.value` (`joined`, `M`) in `run.py`; `f` in `q_search.py` |
| 7 | J(V) = Σ max{0, m − d_V(U)} over the rest | `Case.value` and `f`; the depths d_V(U) come from `cpp/src/evaluator.cpp` (and `cpp/src/lr_eval.cpp` for AT10 and ATS11) |
| 8–9 | Return V when J(V) = 0 | the hits written to the logs |
| 10 | Move V with CMA-ES, keeping a polyhedron and the negative curvature of `N` (stage B) | `worker` in both |
| 11–12 | A limit on the evaluations, and new starting coordinates until the time is up | `max_evals` and the loops of `worker` |

The values used: m = 0.02 (`MARGIN`), lengths divided by the average edge length; a margin of 0.01
for the embedding in space (`EMB`); the angle sums of `N` above 360° + 4° for Q (`NEG`) and
360° + 2° for the others (`THR`), and the same margins in the removal of line 6, so that the
removals stay valid after rounding; for AT10 and ATS11, every face angle at most 89.5°; for CF7,
every face convex; for ATS11, also that the polyhedron is stacked: the 8 tetrahedra given by the graph
point outwards and do not enter each other (`Stack` in `python/acute/lr_stacked.py`). Half of the runs of `run.py` do not start from new random coordinates but continue stage B
from one of the best shapes found so far, moved a little.

## The records

| File | Contents |
|---|---|
| [`records/graphs.json`](records/graphs.json) | The graphs (faces) and the sets `N` that the search used. For T7 the faces are listed in the opposite orientation to `polyhedra/T7.json`, as in the file the search read |
| [`records/q_run.json`](records/q_run.json) | The run of `q_search.py` that gave Q: its random starting shapes, its best shapes in stages A and B, and the polished shape that `q_integerize.py` rounded to Q |
| [`records/CF7_run.json`](records/CF7_run.json), [`T7_run.json`](records/T7_run.json), [`AT10_run.json`](records/AT10_run.json), [`ATS11_run.json`](records/ATS11_run.json) | One run of `run.py` for each that reached a shape all of whose edge unfoldings overlap, with all the runs it continued from (AT10: 36 runs, 146,898 evaluations; ATS11: 2 runs, 6,139 evaluations), and the state of every edge unfolding at each recorded shape |
| [`records/small_integer.json`](records/small_integer.json), [`AT10_round.json`](records/AT10_round.json), [`AT10_round.log`](records/AT10_round.log), [`ATS11_round.json`](records/ATS11_round.json), [`ATS11_round.log`](records/ATS11_round.log) | The integer coordinates of CF7, T7, AT10 and ATS11 in `polyhedra/`, with the ids of the runs they were rounded from |

The coordinates of CF7, T7 and AT10 in `polyhedra/` were rounded from other runs of the same search
than those in `*_run.json`: the runs with the ids in `from_run` (CF7 2010701/16, T7 2076202/8,
AT10 2076201/108). Their raw logs are not in this repository; `*_run.json` show the search reaching
such shapes for the same graphs and sets `N`. The coordinates of ATS11 were rounded from the recorded run
itself (4182009/19).

## Files

| Path | Contents |
|---|---|
| `python/negcurv/q_search.py` | The search for Q |
| `python/negcurv/run.py` | The search for CF7, T7, AT10 and ATS11, and its self-test |
| `python/negcurv/q_integerize.py`, `round_cf7.py`, `round_small.py`, `round_at10.py`, `round_ats11.py` | Rounding to integer coordinates |
| `python/negcurv/pick_run.py` | Writes the record of a run |
| `python/negcurv/check_records.py` | Checks the records (written for this repository) |
| `python/search.py` | CMA-ES (`cmaes`) and the parametrization of the quadrangular pyramid |
| `python/ceval.py`, `python/fasteval.py`, `python/unfold.py` | The evaluator of all spanning trees (C++ through ctypes) and its combinatorial structure |
| `python/reduced_search.py`, `python/search_cf.py` | Fewer spanning trees by Lemma 7; shapes with convex faces |
| `python/acute/` | The evaluator of the LR trees, used for AT10 and ATS11, how far a shape is from being stacked (`lr_stacked.py`), and the starting shapes of the acute search |
| `python/qp_refine.py`, `search_tri.py`, `summarize.py`, `triangulations.py`, `acute/lr_cands.py`, `acute/spiky.py` | Earlier searches; imported for a few functions |
| `python/paths.py` | Where the files are |
| `cpp/` | The evaluators in C++ (`make search` builds them) |
