# Counting the edge unfoldings without overlap

This folder reproduces **Table 3** of the paper ([see the README](../README.md#paper)): for each of
Q, CF7, T7, AT10 and ATS11, the number of edge
unfoldings, the number of MOPUs, and the number of edge unfoldings without overlap (zero). It is the
method of Shiota et al. [SEG+25], as described in Section 2.3 of the paper: rotational unfolding
[SS24] finds the path partial unfoldings whose two end faces overlap, and a zero-suppressed binary
decision diagram (ZDD) counts the edge unfoldings that contain none of them.

`check.py` at the top of the repository proves the same result in another way, by laying out every
edge unfolding and finding a point where two of its faces overlap. The two programs share no code.

## Requirements

- Python 3.8 or later with [mpmath](https://mpmath.org/) (`python3 -m pip install mpmath`).
- git, CMake and a C++17 compiler, to fetch and build the ZDD program.

## Commands

```bash
make zdd
```

fetches [CountingNonoverlappingUnfoldings](https://github.com/ShiotaTakumi/CountingNonoverlappingUnfoldings)
(Shiota et al., CCCG 2025) at a fixed commit, with the ZDD libraries
[TdZdd](https://github.com/kunisura/TdZdd) and
[frontier_basic_tdzdd](https://github.com/junkawahara/frontier_basic_tdzdd) at the commits that it
records, and builds its program `spanning_tree_zdd` into `counting/build/`. Then

```bash
make table
```

(or `python3 counting/count.py --all`) prints

```text
Polyhedron    Edge unfoldings   MOPUs  Without overlap
Q                          45      45                0
CF7                       585     259                0
T7                      1,488     477                0
AT10                  131,976   4,601                0
ATS11                 495,360   7,824                0
```

It takes about 3 minutes, almost all for AT10 and ATS11. `--brute-force` also enumerates all spanning trees
in Python and counts those without overlap, as a check of the ZDD; it gives the same numbers. Any
other polyhedron in the format of [docs/format.md](../docs/format.md) can be given instead of
`--all`: `python3 counting/count.py my_polyhedron.json`.

## What it does

For each polyhedron, [`count.py`](count.py):

1. **Rotational unfolding.** From every face, every simple path of the dual graph is followed depth
   first. Each path partial unfolding is laid out by turning the faces about their hinges into the
   plane of the first face, and whether its two end faces overlap is decided exactly: with interval
   arithmetic, and with exact arithmetic in a field of square roots when the intervals do not
   decide ([`rotational/`](rotational)). A path and its reverse must get the same answer; this is
   checked.
2. **MOPUs.** The paths whose two end faces overlap are the MOPUs (minimal overlapping partial
   unfoldings, in the sense of [SEG+25]; a path and its reverse count once). For each of them a
   witness is found and verified exactly: a rational point strictly inside a triangle of each end face.
3. **Edge unfoldings.** Their number is the number of spanning trees, by the matrix-tree theorem.
4. **ZDD.** The cut edges of an edge unfolding form a spanning tree of the graph of the polyhedron,
   and a path partial unfolding appears in the edge unfolding if and only if none of its hinges is
   cut. `spanning_tree_zdd` builds a ZDD of all spanning trees of the graph of the polyhedron,
   removes by the subsetting method [IM13] every tree that cuts none of the hinges of some MOPU,
   and counts the rest: the edge unfoldings without overlap.

Every edge unfolding that is removed contains a MOPU, whose end faces overlap by a verified witness,
so it overlaps. Conversely, if two faces of an edge unfolding overlap, they overlap in the path
partial unfolding along the path between them [Hir15, DDRW20]; that path is found in step 1, so the
edge unfolding is removed. Hence the count is exact, and zero means that every edge unfolding
overlaps.

Files written for each polyhedron, in `counting/out/<name>/` (not kept in the repository):
`polyhedron.grh` (the edges, `u v`, one per line, numbered in the lexicographic order of their end
vertices), `hinge_sets.jsonl` (the hinges of each MOPU; these two are the input of the ZDD program),
`mopus.jsonl` (each MOPU with its faces, its hinges and its witness) and `summary.json`.

## Files

| Path | Contents |
|---|---|
| [`count.py`](count.py) | The program described above |
| [`rotational/field.py`](rotational/field.py) | Exact arithmetic in a field obtained by adjoining square roots |
| [`rotational/polyhedron.py`](rotational/polyhedron.py) | The polyhedron, with rational coordinates |
| [`rotational/unfolding.py`](rotational/unfolding.py) | Exact placement of a path partial unfolding |
| [`rotational/judge.py`](rotational/judge.py) | Whether the two end faces overlap, and the witness |
| [`trees.py`](trees.py) | The matrix-tree theorem, and the enumeration of spanning trees for `--brute-force` |

## References

- [DDRW20] K. DeSplinter, S. L. Devadoss, J. Readyhough, and B. Wimberly. Unfolding cubes: nets,
  packings, partitions, chords. *Electronic Journal of Combinatorics* 27(4):P4.41, 2020.
  <https://doi.org/10.37236/9796>
- [Hir15] K. Hirose. On the overlap of unfoldings of Archimedean solids (in Japanese). Bachelor's
  thesis, Saitama University, 2015.
- [IM13] H. Iwashita and S. Minato. Efficient top-down ZDD construction techniques using recursive
  specifications. Technical Report TCS-TR-A-13-69, Hokkaido University, 2013.
- [SEG+25] T. Shiota, Y. Enomoto, M. Gorobe, T. Horiyama, T. Kamata, T. Saitoh, and R. Uehara. The
  number of non-overlapping unfoldings in convex polyhedra. In *Proc. 37th Canadian Conference on
  Computational Geometry (CCCG 2025)*, pages 133–139, 2025.
- [SS24] T. Shiota and T. Saitoh. Overlapping edge unfoldings for convex regular-faced polyhedra.
  *Theoretical Computer Science* 1002:114593, 2024. <https://doi.org/10.1016/j.tcs.2024.114593>
