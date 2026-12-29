# Changelog

## 1.6.0 (2026-12-29)

- **The paper is on arXiv**: [arXiv:2612.42907](https://arxiv.org/abs/2612.42907). Its PDF (`paper/`) is
  removed from this repository, and the documents link to arXiv instead.
- The programs, the coordinates and the records are the same as in 1.4.0.

## 1.5.1 (2026-12-24)

- **The paper** is revised (`paper/Smallest_Ununfoldable_Polyhedra.pdf`, built on 23 December 2026, 15
  pages). Section 1 now defines an overlapping edge unfolding and shows one in a new Figure 1 (a regular
  12-gonal prism), so the numbers of the other figures go up by one. The smallest known convex
  polyhedron all of whose edge unfoldings overlap, mentioned there, is now the one with 62 vertices and
  78 faces. The paragraph on stacked polyhedra and a few sentences of Sections 3 and 5 are reworded, and
  the figure of T7 is larger. The theorems, Algorithm 1, the tables and the coordinates are unchanged.
- The programs, the coordinates and the records are the same as in 1.4.0.

## 1.5.0 (2026-12-22)

- **The paper**, "The Smallest Ununfoldable Polyhedra Have Five Vertices and Five Faces" (preprint, in
  English, 15 pages), is added: `paper/Smallest_Ununfoldable_Polyhedra.pdf`. The MIT licence of this
  repository does not cover it.
- The programs, the coordinates and the records are the same as in 1.4.0.

## 1.4.0 (2026-12-22)

- **ATS11**, a polyhedron with 11 vertices and 18 faces, all acute triangles, that is stacked (made from a
  tetrahedron by gluing tetrahedra to it face to face), all of whose edge unfoldings overlap
  (`polyhedra/ATS11.json`). `check.py --all` checks it too (its 495,360 edge unfoldings take about ten
  minutes), and `make table` counts its edge unfoldings without overlap (zero).
- **`tools/stacked_check.py`**: checks exactly that a polyhedron is stacked. The tests cover ATS11
  (without its edge unfoldings) and this check.
- **`search/`**: the search for ATS11 (`run.py` with the constraint that the shape is stacked, and
  `round_ats11.py`), and the records of the run it was rounded from.
- Pictures: ATS11 is added to `docs/img/polyhedra_turning.svg`. It has no animation of its edge
  unfoldings (too many).

## 1.3.0 (2026-12-19)

- **`search/`**: the search that found the coordinates of Q, CF7, T7 and AT10 (Section 3 and
  Algorithm 1 of the paper), as it was run, with its comments translated into English, and records
  of its runs (`search/records/`): the run that gave Q, a run for each of CF7, T7 and AT10 that
  reached a shape all of whose edge unfoldings overlap, and the integer coordinates of CF7, T7 and
  AT10 with the ids of the runs they were rounded from. `make search` builds its evaluators (C++),
  and `make records` checks the records: the last shapes of the recorded runs have all their edge
  unfoldings overlapping, and the recorded integer coordinates are those of `polyhedra/`. It needs
  NumPy and works in floating point; the proofs remain `check.py` and `counting/`.
- **ON7 is removed** (`polyhedra/ON7.json`, the animations of its edge unfoldings, and its parts of
  the tests and the documents); it is in versions 1.0.0 to 1.2.0. The picture of the polyhedra
  turning is now `docs/img/polyhedra_turning.svg` (Q, CF7, T7 and AT10).

## 1.2.0 (2026-12-19)

- **AT10**, a polyhedron with 10 vertices and 16 faces, all acute triangles, all of whose edge
  unfoldings overlap (`polyhedra/AT10.json`). `check.py --all` checks it too (its 131,976 edge
  unfoldings take about three and a half minutes).
- **New coordinates of CF7 and T7**: those of the paper. The graphs, the vertex names and the
  vertices of negative curvature are the same; the coordinates of version 1.1.0, whose edge
  unfoldings also all overlap, are replaced.
- **`counting/`**: counts the edge unfoldings without overlap by rotational unfolding with exact
  arithmetic and a ZDD, the method of Shiota et al. (CCCG 2025), and reproduces Table 3 of the paper
  (`make zdd`, then `make table`). It needs mpmath, and fetches the ZDD program of
  CountingNonoverlappingUnfoldings at a fixed commit.
- The tests cover AT10 (without its edge unfoldings, and checking that every face angle is acute).
- Pictures: `docs/img/five_polyhedra.svg` (with AT10) replaces `docs/img/four_polyhedra.svg`, and the
  animations of the edge unfoldings of CF7 and T7 are redrawn for the new coordinates. AT10 has no
  animation of its edge unfoldings (too many).

## 1.1.0 (2026-12-05)

- The four polyhedra turning about a vertical axis, at the top of the README (`docs/img/four_polyhedra.svg`,
  made by `tools/spin_svg.py`), and the authors and the results at the top of the README.

## 1.0.0 (2026-12-05)

- The four polyhedra Q, CF7, T7 and ON7, with integer coordinates (`polyhedra/`).
- `check.py`: checks exactly that a polyhedron is topologically convex and that every edge unfolding
  of it overlaps (Python standard library only).
- Tests, and the documents `docs/polyhedra.md`, `docs/verification.md` and `docs/format.md`.
- Animations of all edge unfoldings of the four polyhedra (`docs/img/`, made by `tools/unfoldings_svg.py`),
  with Markdown pages that show them one page at a time on GitHub (`docs/img/README.md`, made by
  `tools/unfoldings_md.py`) and an HTML page that does the same in a browser (`docs/unfoldings.html`).
