# Small Ununfoldable Polyhedra

**Takumi Shiota** (University of Hyogo), **Tonan Kamata** and **Ryuhei Uehara** (Japan Advanced
Institute of Science and Technology)

![The polyhedra Q, CF7, T7 and ON7, each turning about a vertical axis](docs/img/four_polyhedra.svg)

We give four small polyhedra all of whose edge unfoldings overlap, and a program that checks this
from their integer coordinates, exactly, with nothing but Python. The smallest, **Q**, is a
quadrangular pyramid with 5 vertices and 5 faces. It refutes the conjecture of Akitaya et al. that
every polyhedron with fewer than 6 vertices or fewer than 6 faces has an edge unfolding without
overlap, and it has the fewest possible vertices and the fewest possible faces. **CF7**, whose faces
are all convex, and **T7**, whose faces are all triangles, have fewer vertices and fewer faces than
the earlier examples of their kinds. **ON7** has only one vertex of negative curvature.

| Polyhedron | Kind of faces | Vertices | Faces | Vertices of negative curvature | Edge unfoldings | Overlapping |
|---|---|---:|---:|---:|---:|---:|
| **Q** (quadrangular pyramid) | non-convex allowed | **5** | **5** | 2 | 45 | 45 |
| **CF7** (convex faces, 7 vertices) | all convex | **7** | **8** | 3 | 585 | 585 |
| **T7** (triangles, 7 vertices) | all triangles | **7** | **10** | 3 | 1,488 | 1,488 |
| **ON7** (one negative-curvature vertex, 7 vertices) | non-convex allowed | 7 | 8 | **1** | 585 | 585 |

The coordinates are in [`polyhedra/`](polyhedra) and, as tables, in
[docs/polyhedra.md](docs/polyhedra.md).

![The 45 edge unfoldings of Q, opening from the closed pyramid; the regions where two faces overlap turn red](docs/img/Q_unfoldings.svg)

*The 45 edge unfoldings of Q, in the order of `python3 check.py -v polyhedra/Q.json`. Each opens
from the closed pyramid, and the regions where two faces overlap turn red. The picture is drawn in
floating point by [`tools/unfoldings_svg.py`](tools/unfoldings_svg.py); the proof that every
unfolding overlaps is `check.py`.*

**The animations of all edge unfoldings of the four polyhedra, 45 to a page:
[docs/img/README.md](docs/img/README.md).**

## Background

An **edge unfolding** of a polyhedron is obtained by cutting it along some of its edges and laying
the faces flat in the plane in one piece. It **overlaps** if two distinct faces have intersecting
interiors. Dürer's problem asks whether every convex polyhedron has an edge unfolding without
overlap [DO07, Open Problem 21.1]. Without convexity the answer is no: there are polyhedra all of
whose edge unfoldings overlap. Bern et al. [BDE+03] required these to be **topologically convex**
(their graph is the graph of a convex polyhedron), so that the answer does not come from holes or
other features that a convex polyhedron cannot have, and called them **ununfoldable**. Since then,
smaller and smaller ones have been found:

| Kind of faces | Polyhedron | Vertices | Faces |
|---|---|---:|---:|
| convex | Bern et al. [BDE+03] | 20 | 24 |
| convex | Grünbaum [Gru02] | 13 | 13 |
| convex | Lubiw and Lucier [LL05, Luc06] | 8 | 9 |
| convex | **CF7 (here)** | **7** | **8** |
| triangles | Bern et al. [BDE+03] | 20 | 36 |
| triangles | Lubiw and Lucier [LL05, Luc06] | 10 | 16 |
| acute triangles | Demaine et al. [DDE20] | 20 | 36 |
| triangles | **T7 (here)** | **7** | **10** |
| non-convex allowed | Akitaya et al. [ADE+22] | 7 | 6 |
| non-convex allowed | Akitaya et al. [ADE+22] | 6 | 7 |
| non-convex allowed | **Q (here)** | **5** | **5** |

## What is new

- **Q** is a quadrangular pyramid with 5 vertices and 5 faces; its base is a non-convex
  quadrilateral. Akitaya et al. conjectured that every polyhedron with fewer than 6 vertices or
  fewer than 6 faces, and in particular every quadrangular pyramid, has an edge unfolding without
  overlap [ADE+22, Conjecture 9 and Section 4]. Q refutes this. It is also the smallest possible,
  in vertices and in faces at the same time: a polyhedron with 4 vertices or 4 faces is a
  tetrahedron, and every tetrahedron has an edge unfolding without overlap [DiB90,
  Theorem 3.2.1; ADE+22].
- **CF7** has only convex faces, and 7 vertices and 8 faces: one vertex and one face fewer than the
  polyhedron of Lubiw and Lucier.
- **T7** has only triangular faces, and 7 vertices and 10 faces: 3 vertices and 6 faces fewer than
  the polyhedron of Lubiw and Lucier.
- **ON7** has only one vertex of negative curvature (a vertex where the face angles sum to more
  than 360°); in the earlier examples above, as we reconstructed them, at least two vertices have
  negative curvature. We do not know whether one is the fewest possible. A polyhedron with no
  vertex of negative curvature need not be convex, but all convex polyhedra are among them, so the
  question for zero includes Dürer's problem.

The repository is called *Small*, not *Smallest*: only Q is known to be the smallest of its kind.

## Quick start

Python 3.8 or later is all that is needed (standard library only; no packages to install).

```bash
git clone https://github.com/ShiotaTakumi/SmallUnunfoldablePolyhedra.git
```

```bash
cd SmallUnunfoldablePolyhedra
```

```bash
python3 check.py --all
```

The four polyhedra take about one second together. The exit status is 0 when every polyhedron
passes every check. The output for Q:

```text
Q  (polyhedra/Q.json)
  5 vertices, 8 edges, 5 faces (4 triangles, 1 quadrilateral)
  non-convex faces: dcba
  PASS  combinatorics: closed surface, consistently oriented, V - E + F = 2, 3-connected graph
  PASS  faces: planar, simple, no straight angles, no two faces at an edge in one plane
  PASS  embedding: faces meet only in shared edges and vertices; signed volume 1 > 0
  angle sums in degrees: a 27.159, b 17.462, c 215.138, d 386.290, p 433.952
  negative curvature (angle sum > 360, interval arithmetic): d, p (2)
  note  no set of vertices other than all of them has curvatures summing to a multiple of 360,
        so cutting along a forest other than a spanning tree never gives a flat piece
  spanning trees of the dual graph: 45 (the matrix-tree theorem gives the same number)
  PASS  edge unfoldings with a verified witness of overlap: 45 / 45   (widest interval 6.6e-45)
  RESULT  Q is a topologically convex polyhedron, and every edge unfolding of it overlaps.
```

To see every edge unfolding with the two faces that overlap in it and the point where they do:

```bash
python3 check.py -v polyhedra/Q.json
```

The same with `make`:

| Command | What it does | Time here |
|---|---|---|
| `make check` | `python3 check.py --all` | 1 s |
| `make test` | The tests in [`tests/`](tests) | 2.5 s |
| `make docs` | Regenerates [docs/polyhedra.md](docs/polyhedra.md) from the data and the results of `check.py` | 1 s |
| `make figures` | Regenerates the pictures in `docs/img/`: the four polyhedra turning, the edge unfoldings of Q above, and those of CF7, T7 and ON7 in pages of 45 unfoldings; then the pages that show them on GitHub ([docs/img/README.md](docs/img/README.md)) | 20 s |

Measured on macOS 26.5 (arm64) with Python 3.12. `check.py --all` and the tests were also run with
Python 3.9 and 3.15, with the same results.

## What `check.py` checks

For each polyhedron, in this order (details in [docs/verification.md](docs/verification.md)):

1. **Combinatorics** (exact): every edge lies on exactly two faces, the faces are oriented
   consistently, the faces around every vertex form one cycle, V − E + F = 2, and the graph is
   3-connected. So the surface is a sphere, and by Steinitz's theorem the polyhedron is
   topologically convex.
2. **Faces** (exact rationals): every face is planar and a simple polygon with no straight angle, and
   the two faces at every edge are not in one plane.
3. **Embedding** (exact rationals): two faces meet only in the edges and vertices they share, and the
   faces are listed counterclockwise seen from outside.
4. **Angle sums** (interval arithmetic): the vertices of negative curvature are found. As a note, the
   program also checks that no proper set of vertices has curvatures summing to a multiple of 360°;
   then even a definition of edge unfolding that allows cutting along a forest gives only spanning
   trees.
5. **Every edge unfolding** (exact rationals and interval arithmetic): all spanning trees of the
   dual graph are enumerated, and their number is compared with the matrix-tree theorem. Each
   unfolding is laid out with intervals, and a **witness of overlap** is verified: a rational point
   that lies strictly inside two different faces. Floating point is used only to look for candidate
   points; it decides nothing.

No certificates are stored: with 45 to 1,488 edge unfoldings, it is simpler to check all of them
again each time.

## Checking another polyhedron

Write it as a JSON file with integer (or `"p/q"`) coordinates and faces listed counterclockwise
seen from outside ([docs/format.md](docs/format.md)), and run

```bash
python3 check.py my_polyhedron.json
```

If the file is not a topologically convex polyhedron, `check.py` says which check fails. If some
edge unfolding is not shown to overlap, it lists those unfoldings and exits with status 1. That does
not prove that they are free of overlap: the program proves overlap, never its absence.

## Status

- Everything that `check.py` reports as PASS is exact: steps 1 to 3 use rational arithmetic, and
  steps 4 and 5 use interval arithmetic that rounds outward.
- The results of `check.py` agree with earlier computations made with other programs in our
  working repository (see [PROVENANCE.md](PROVENANCE.md)), and the tests in [`tests/`](tests)
  include polyhedra that do have edge unfoldings without overlap.
- Proofs of the four results that can be followed by hand, and how the polyhedra were found, will
  be in the paper (in preparation). They are not in this repository.

## Talk

The four polyhedra were presented at the 41st meeting on the science, mathematics and education of
origami (Japan Origami Academic Society, University of Tsukuba, 14 November 2026):
[slides (in Japanese)](https://shiotatakumi.github.io/MyPage/contents/261114-Ununfoldable-JOSME-41/).

## Use of AI

The program, the tests, the tools, the figures and the documents of this repository were written
with the help of an AI assistant (Claude Opus 5.5, Anthropic). The authors checked all of them.
Takumi Shiota takes full responsibility for the contents of this repository.

## Layout

| Path | Contents |
|---|---|
| [`check.py`](check.py) | The checker (one file, standard library only) |
| [`polyhedra/`](polyhedra) | The four polyhedra: `Q.json`, `CF7.json`, `T7.json`, `ON7.json` |
| [`docs/polyhedra.md`](docs/polyhedra.md) | Coordinates, faces and angle sums of the four polyhedra (generated) |
| [`docs/verification.md`](docs/verification.md) | What each step checks, how, and what has to be trusted |
| [`docs/format.md`](docs/format.md) | The input format, and the error messages |
| [`tests/`](tests) | Tests of the checker |
| [`docs/img/`](docs/img/README.md) | Animations (generated): `four_polyhedra.svg` at the top of this page; the edge unfoldings in `Q_unfoldings.svg`, and in `CF7_unfoldings/`, `T7_unfoldings/`, `ON7_unfoldings/` in pages of 45, each with a Markdown page to see it on GitHub |
| [`docs/unfoldings.html`](docs/unfoldings.html) | The same pages, outside GitHub: open it in a browser and turn the pages with the arrow keys |
| [`tools/polyhedra_md.py`](tools/polyhedra_md.py) | Writes `docs/polyhedra.md` |
| [`tools/spin_svg.py`](tools/spin_svg.py) | Writes the animation of the four polyhedra turning |
| [`tools/unfoldings_svg.py`](tools/unfoldings_svg.py) | Writes the animations of the edge unfoldings |
| [`tools/unfoldings_md.py`](tools/unfoldings_md.py) | Writes the Markdown pages in `docs/img/` |
| [`CHANGELOG.md`](CHANGELOG.md), [`PROVENANCE.md`](PROVENANCE.md) | Versions; where the files come from |

## Citation, licence

- To cite this repository: [CITATION.cff](CITATION.cff) (GitHub shows it under "Cite this
  repository"). Archived at Zenodo: [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24837762.svg)](https://doi.org/10.5281/zenodo.24837762)
  - All versions: <https://doi.org/10.5281/zenodo.24837762>
  - Version 1.1.0 (2026-12-05): <https://doi.org/10.5281/zenodo.24852238>
  - Version 1.0.0 (2026-12-05): <https://doi.org/10.5281/zenodo.24837763>
- Licence: MIT ([LICENSE](LICENSE)). It covers the program, the coordinates and the documents.

## References

- [ADE+22] H. A. Akitaya, E. D. Demaine, D. Eppstein, T. Tachi, and R. Uehara. Ununfoldable
  polyhedra with 6 vertices or 6 faces. *Computational Geometry: Theory and Applications* 103:101857,
  2022. <https://doi.org/10.1016/j.comgeo.2021.101857>
- [BDE+03] M. Bern, E. D. Demaine, D. Eppstein, E. Kuo, A. Mantler, and J. Snoeyink. Ununfoldable
  polyhedra with convex faces. *Computational Geometry: Theory and Applications* 24(2):51–62, 2003.
  <https://doi.org/10.1016/S0925-7721(02)00091-3>
- [DDE20] E. D. Demaine, M. L. Demaine, and D. Eppstein. Acutely triangulated, stacked, and very
  ununfoldable polyhedra. In *Proc. 32nd Canadian Conference on Computational Geometry (CCCG 2020)*,
  pages 106–113, 2020.
- [DiB90] J. DiBiase. *Polytope Unfolding*. Undergraduate thesis, Smith College, 1990.
- [DO07] E. D. Demaine and J. O'Rourke. *Geometric Folding Algorithms: Linkages, Origami,
  Polyhedra*. Cambridge University Press, 2007. <https://doi.org/10.1017/CBO9780511735172>
- [Gru02] B. Grünbaum. No-net polyhedra. *Geombinatorics* 11:111–114, 2002.
- [LL05] A. Lubiw and B. Lucier. Local overlaps in unfoldings of polyhedra. Abstract, 15th Annual
  Fall Workshop on Computational Geometry and Visualization, 2005.
- [Luc06] B. Lucier. *Unfolding and Reconstructing Polyhedra*. Master's thesis, University of
  Waterloo, 2006.
