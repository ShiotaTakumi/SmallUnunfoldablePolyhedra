# Small Ununfoldable Polyhedra

**Takumi Shiota** (University of Hyogo), **Tonan Kamata** and **Ryuhei Uehara** (Japan Advanced
Institute of Science and Technology)

![The polyhedra Q, CF7, T7, AT10 and ATS11, each turning about a vertical axis](docs/img/polyhedra_turning.svg)

We give five small polyhedra all of whose edge unfoldings overlap, and a program that checks this
from their integer coordinates, exactly, with nothing but Python. The smallest, **Q**, is a
quadrangular pyramid with 5 vertices and 5 faces. It refutes the conjecture of Akitaya et al. that
every polyhedron with fewer than 6 vertices or fewer than 6 faces has an edge unfolding without
overlap, and it has the fewest possible vertices and the fewest possible faces. **CF7**, whose faces
are all convex, **T7**, whose faces are all triangles, **AT10**, whose faces are all acute
triangles, and **ATS11**, whose faces are all acute triangles and which is stacked (made by gluing
tetrahedra together face to face), have fewer vertices and fewer faces than the earlier examples of
their kinds. A second program, in [`counting/`](counting), counts the edge unfoldings without overlap
by rotational unfolding and a ZDD, as in Section 4 of our [paper](#paper) (Table 3), and
[`search/`](search) holds the search that found the coordinates (Section 3 of the paper) with the
records of its runs.

| Polyhedron | Kind of faces | Vertices | Faces | Vertices of negative curvature | Edge unfoldings | Overlapping |
|---|---|---:|---:|---:|---:|---:|
| **Q** (quadrangular pyramid) | non-convex allowed | **5** | **5** | 2 | 45 | 45 |
| **CF7** (convex faces, 7 vertices) | all convex | **7** | **8** | 3 | 585 | 585 |
| **T7** (triangles, 7 vertices) | all triangles | **7** | **10** | 3 | 1,488 | 1,488 |
| **AT10** (acute triangles, 10 vertices) | all acute triangles | **10** | **16** | 6 | 131,976 | 131,976 |
| **ATS11** (acute triangles, stacked, 11 vertices) | all acute triangles, stacked | **11** | **18** | 7 | 495,360 | 495,360 |

The coordinates are in [`polyhedra/`](polyhedra) and, as tables, in
[docs/polyhedra.md](docs/polyhedra.md). Version 1.2.0 replaced the coordinates of CF7 and T7 by those
of the paper; the earlier ones, whose edge unfoldings also all overlap, are in version 1.1.0. Versions
1.0.0 to 1.2.0 also have ON7, a polyhedron with 7 vertices and 8 faces and only one vertex of
negative curvature; it was removed in version 1.3.0.

![The 45 edge unfoldings of Q, opening from the closed pyramid; the regions where two faces overlap turn red](docs/img/Q_unfoldings.svg)

*The 45 edge unfoldings of Q, in the order of `python3 check.py -v polyhedra/Q.json`. Each opens
from the closed pyramid, and the regions where two faces overlap turn red. The picture is drawn in
floating point by [`tools/unfoldings_svg.py`](tools/unfoldings_svg.py); the proof that every
unfolding overlaps is `check.py`.*

**The animations of all edge unfoldings of Q, CF7 and T7, 45 to a page:
[docs/img/README.md](docs/img/README.md).** (AT10 and ATS11 have 131,976 and 495,360 edge
unfoldings, too many to animate.)

**The paper: [arXiv:2612.42907](https://arxiv.org/abs/2612.42907)** (in English, 15 pages).

## Background

An **edge unfolding** of a polyhedron is obtained by cutting it along some of its edges and laying
the faces flat in the plane in one piece. It **overlaps** if two distinct faces have intersecting
interiors. Dürer's problem asks whether every convex polyhedron has an edge unfolding without
overlap [DO07, Open Problem 21.1]. Without convexity the answer is no: there are polyhedra all of
whose edge unfoldings overlap. Bern et al. [BDE+03] required these to be **topologically convex**
(their graph is the graph of a convex polyhedron), so that the answer does not come from holes or
other features that a convex polyhedron cannot have, and called them **ununfoldable**. Since then,
smaller and smaller ones have been found. In the table, a **stacked** polyhedron is one made from a
tetrahedron by gluing tetrahedra to it, one at a time, each to one triangular face of what is there
and sharing nothing else with it. Demaine et al. [DDE20] asked whether a stacked polyhedron with acute
faces can be ununfoldable; Seamons [Sea26] answered this in December 2026 with 24 vertices.

| Kind of faces | Polyhedron | Vertices | Faces |
|---|---|---:|---:|
| convex | Bern et al. [BDE+03] | 20 | 24 |
| convex | Grünbaum [Gru02] | 13 | 13 |
| convex | Lubiw and Lucier [LL05, Luc06] | 8 | 9 |
| convex | **CF7 (here)** | **7** | **8** |
| triangles | Bern et al. [BDE+03] | 20 | 36 |
| triangles | Lubiw and Lucier [LL05, Luc06] | 10 | 16 |
| triangles | **T7 (here)** | **7** | **10** |
| acute triangles | Demaine et al. [DDE20] | 20 | 36 |
| acute triangles | **AT10 (here)** | **10** | **16** |
| acute triangles, stacked | Seamons [Sea26] | 24 | 44 |
| acute triangles, stacked | **ATS11 (here)** | **11** | **18** |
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
- **AT10** has only acute triangular faces (every face angle is less than 90°), and 10 vertices and
  16 faces: 10 vertices and 20 faces fewer than the polyhedron of Demaine et al. It is not stacked.
- **ATS11** has only acute triangular faces and is stacked (8 tetrahedra), and has 11 vertices and 18
  faces: 13 vertices and 26 faces fewer than the polyhedron of Seamons.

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

Q, CF7 and T7 take about two seconds together; AT10, with 131,976 edge unfoldings, takes about two
and a half minutes, and ATS11, with 495,360, about ten minutes. The exit status is 0 when every
polyhedron passes every check. The output for Q:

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

The tests (`make test`) check, exactly, that the faces of AT10 and ATS11 are acute. That ATS11 is
stacked is checked, also exactly, by

```bash
python3 tools/stacked_check.py
```

To see every edge unfolding with the two faces that overlap in it and the point where they do:

```bash
python3 check.py -v polyhedra/Q.json
```

The same with `make`:

| Command | What it does | Time here |
|---|---|---|
| `make check` | `python3 check.py --all` | 13 min |
| `make test` | The tests in [`tests/`](tests) | 2 s |
| `make docs` | Regenerates [docs/polyhedra.md](docs/polyhedra.md) from the data and the results of `check.py` | 13 min |
| `make figures` | Regenerates the pictures in `docs/img/`: the five polyhedra turning, the edge unfoldings of Q above, and those of CF7 and T7 in pages of 45 unfoldings; then the pages that show them on GitHub ([docs/img/README.md](docs/img/README.md)) | 30 s |
| `make zdd` | Fetches and builds the ZDD program for `counting/` (needs git, CMake and a C++17 compiler; see [counting/README.md](counting/README.md)) | 12 s |
| `make table` | Table 3 of the paper: `python3 counting/count.py --all` (needs mpmath) | 3 min |
| `make search` | Builds the evaluators of the search in `search/` (needs a C++17 compiler; see [search/README.md](search/README.md)) | 2 s |
| `make records` | Checks the records of the search that found the polyhedra (needs NumPy) | 15 s |

Measured on macOS 15.3 (Apple M3 Ultra) with Python 3.12. The tests and `check.py` for Q, CF7 and T7
were also run with Python 3.9, with the same results.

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

No certificates are stored: with 45 to 495,360 edge unfoldings, it is simpler to check all of them
again each time.

## Counting the edge unfoldings without overlap

[`counting/`](counting) reproduces Table 3 of the paper by the method of Section 2.3 there
(Shiota et al., CCCG 2025): rotational unfolding, with exact arithmetic, finds every path partial
unfolding whose two end faces overlap (the MOPUs), and a ZDD counts the edge unfoldings that contain
none of them. It shares no code with `check.py`.

```bash
make table
```

```text
Polyhedron    Edge unfoldings   MOPUs  Without overlap
Q                          45      45                0
CF7                       585     259                0
T7                      1,488     477                0
AT10                  131,976   4,601                0
ATS11                 495,360   7,824                0
```

It needs mpmath, and `make zdd` fetches and builds the ZDD program of CountingNonoverlappingUnfoldings
at a fixed commit. Details: [counting/README.md](counting/README.md).

## The search that found the polyhedra

[`search/`](search) holds the program with which the coordinates of Q, CF7, T7, AT10 and ATS11 were
found (Algorithm 1 of the paper): the vertices to be made of negative curvature are fixed first, the edge
unfoldings that must overlap by two lemmas on such vertices are set aside, and the coordinates are
moved with CMA-ES until all the other edge unfoldings overlap. It works in floating point and proves
nothing; its results were rounded to the integer coordinates in [`polyhedra/`](polyhedra), which
`check.py` and `counting/` prove. It also holds the records of the runs.

```bash
make records
```

builds the evaluators (C++) and checks, with NumPy, that the last shapes of the recorded runs have all
their edge unfoldings overlapping and that the recorded integer coordinates are those of
`polyhedra/`. Details, and how to run the search: [search/README.md](search/README.md).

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
- The results of `check.py` agree with those of [`counting/`](counting), which shares no code with
  it, and with earlier computations made with other programs in our working repository (see
  [PROVENANCE.md](PROVENANCE.md)). The tests in [`tests/`](tests) include polyhedra that do have edge
  unfoldings without overlap.
- The program of the search that found the polyhedra (Section 3 of the paper) and the records of its
  runs are in [`search/`](search).
- The proof that Q has the fewest vertices and the fewest faces is in the paper (Theorem 9). Proofs by
  hand that every edge unfolding of these polyhedra overlaps are not in this repository.

## Paper

T. Kamata, T. Shiota, and R. Uehara. The Smallest Ununfoldable Polyhedra Have Five Vertices and Five
Faces. [arXiv:2612.42907](https://arxiv.org/abs/2612.42907), December 2026 (15 pages). Versions 1.5.0 and
1.5.1 of this repository contained earlier versions of its PDF.

A Japanese version was submitted on 22 December 2026: T. Kamata, T. Shiota, and R. Uehara. The minimum
numbers of vertices and faces of polyhedra all of whose edge unfoldings overlap (in Japanese). IPSJ SIG
Technical Report, Algorithms (AL211), to appear.

"The paper" on this page and in [`counting/`](counting/README.md) means this paper; the sections, the
tables and Algorithm 1 have the same numbers in the two versions. Its Table 2 lists
the coordinates of Q, CF7, T7, AT10 and ATS11, and its Table 3 the numbers that `make table` prints.

## Talk

Q, CF7, T7 and ON7 (with the earlier coordinates of CF7 and T7; see versions 1.0.0 to 1.2.0) were
presented at the 41st meeting on the science, mathematics and education of origami (Japan Origami
Academic Society, University of Tsukuba, 14 November 2026):
[slides (in Japanese)](https://shiotatakumi.github.io/MyPage/contents/261114-Ununfoldable-JOSME-41/).

## Use of AI

The programs, the tests, the tools, the figures and the documents of this repository were written
with the help of AI assistants (Claude Opus 5.6 and Claude Fable 5.2, Anthropic). The authors checked
all of them. Takumi Shiota takes full responsibility for the contents of this repository. For the
paper, see its acknowledgements.

## Layout

| Path | Contents |
|---|---|
| [`check.py`](check.py) | The checker (one file, standard library only) |
| [`polyhedra/`](polyhedra) | The five polyhedra: `Q.json`, `CF7.json`, `T7.json`, `AT10.json`, `ATS11.json` |
| [`counting/`](counting/README.md) | Counting the edge unfoldings without overlap by rotational unfolding and a ZDD (Table 3 of the paper) |
| [`search/`](search/README.md) | The search that found the coordinates (Section 3 of the paper), and the records of its runs |
| [`docs/polyhedra.md`](docs/polyhedra.md) | Coordinates, faces and angle sums of the five polyhedra (generated) |
| [`docs/verification.md`](docs/verification.md) | What each step checks, how, and what has to be trusted |
| [`docs/format.md`](docs/format.md) | The input format, and the error messages |
| [`tests/`](tests) | Tests of the checker and of `tools/stacked_check.py` |
| [`docs/img/`](docs/img/README.md) | Animations (generated): `polyhedra_turning.svg` at the top of this page; the edge unfoldings in `Q_unfoldings.svg`, and in `CF7_unfoldings/` and `T7_unfoldings/` in pages of 45, each with a Markdown page to see it on GitHub |
| [`docs/unfoldings.html`](docs/unfoldings.html) | The same pages, outside GitHub: open it in a browser and turn the pages with the arrow keys |
| [`tools/polyhedra_md.py`](tools/polyhedra_md.py) | Writes `docs/polyhedra.md` |
| [`tools/stacked_check.py`](tools/stacked_check.py) | Checks exactly that a polyhedron is stacked (ATS11) |
| [`tools/spin_svg.py`](tools/spin_svg.py) | Writes the animation of the five polyhedra turning |
| [`tools/unfoldings_svg.py`](tools/unfoldings_svg.py) | Writes the animations of the edge unfoldings |
| [`tools/unfoldings_md.py`](tools/unfoldings_md.py) | Writes the Markdown pages in `docs/img/` |
| [`CHANGELOG.md`](CHANGELOG.md), [`PROVENANCE.md`](PROVENANCE.md) | Versions; where the files come from |

## Citation, licence

- To cite this repository: [CITATION.cff](CITATION.cff) (GitHub shows it under "Cite this
  repository"). Archived at Zenodo: [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24837762.svg)](https://doi.org/10.5281/zenodo.24837762)
  - All versions: <https://doi.org/10.5281/zenodo.24837762>
  - Version 1.6.0 (2026-12-29): <https://doi.org/10.5281/zenodo.25739372>
  - Version 1.5.1 (2026-12-24): <https://doi.org/10.5281/zenodo.25571538>
  - Version 1.5.0 (2026-12-22): <https://doi.org/10.5281/zenodo.25522092>
  - Version 1.4.0 (2026-12-22): <https://doi.org/10.5281/zenodo.25518648>
  - Version 1.3.0 (2026-12-19): <https://doi.org/10.5281/zenodo.25417950>
  - Version 1.2.0 (2026-12-19): <https://doi.org/10.5281/zenodo.25417328>
  - Version 1.1.0 (2026-12-05): <https://doi.org/10.5281/zenodo.24852238>
  - Version 1.0.0 (2026-12-05): <https://doi.org/10.5281/zenodo.24837763>
- Licence: MIT ([LICENSE](LICENSE)). It covers the program, the coordinates and the documents.
  The paper is not in this repository; it is on arXiv under CC BY 4.0.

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
- [Sea26] J. W. G. Seamons. Stacked polyhedra with acute faces and no one-piece edge unfolding: a
  24-vertex witness and a family requiring linearly many pieces. Preprint, Zenodo, December 2026.
  <https://doi.org/10.5281/zenodo.25263191>
