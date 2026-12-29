# Provenance

The polyhedra were found and checked in a private working repository of the authors. Their
coordinates, the exact part of the program in [`counting/`](counting), and the search with its
records in [`search/`](search) were copied from there; everything else in this repository was
written for its releases.

## Source of the coordinates

Private repository `UnunfoldablePolyhedra`. The commit dates of a private repository cannot be
checked from outside; the public record starts with the first commit of this repository and its
releases.

Version 1.4.0 (ATS11), commit `a2853b45c78908b8983a66f041e7f576ebff5529` (2026-12-22; the source file
was last changed in commit `b7679db5f4d8af482369e9e8ce15d1054c3b84b9`, 2026-12-22 15:46 +0900):

| Here | Taken from | SHA-256 of the source file |
|---|---|---|
| `polyhedra/ATS11.json` | `results/negcurv/new/AST11.json` | `3abc889b57f51b4fb25257e29f82be74be91e9194da75eb2b71ed5471d0fa969` |

In the working repository this polyhedron has the provisional name AST11. The vertices are the same
integers in the same order, and the faces the same lists.

Version 1.2.0 (CF7, T7 and AT10), commit `2b7bd1abe7619818fed93d21e0dacecda38a0f06` (2026-12-19; the
three source files were last changed in commit `a47542fc6792540725f8bf794f72672bb9cd23aa`,
2026-12-18 09:32 +0900):

| Here | Taken from | SHA-256 of the source file |
|---|---|---|
| `polyhedra/CF7.json` | `results/negcurv/new/CF7.json` | `afeb71884d9667ea37b661a29bcdce50d2581c189b4db5a579c78fa9330930b0` |
| `polyhedra/T7.json` | `results/negcurv/new/T7.json` | `684d09c557712df3b77392422b80809ee2a10c03d029c37a387b08969c9f94c5` |
| `polyhedra/AT10.json` | `results/negcurv/new/AT10.json` | `bb28c9fb36c2b0e3e8211ce1dbe7de49d8c98b46f62e904c84271e29d1a7dfa8` |

These are the coordinates of the paper. The vertices are the same integers in the same order, and
the faces the same lists; only the keys `name` and `description` were rewritten. CF7 and T7 have the
same graphs, the same vertex names and the same vertices of negative curvature as in version 1.1.0,
but other coordinates.

Version 1.0.0 (Q and ON7, which have not changed since, and the earlier CF7 and T7), commit
`fa7e7e8b2c5f780e995118b08f5c75a13248f211` (2026-11-29 20:37 +0900):

| Here | Taken from | SHA-256 of the source file |
|---|---|---|
| `polyhedra/Q.json` | `examples/Q_integer.json` | `023d2edc748d1e99719bbfb6b94a642822b3367481280dc977bc463d3e72e990` |
| `polyhedra/CF7.json` | `examples/CF7_integer.json` | `16579ce0bc2e7b15c8c3b79fba98a5313297f1f27c9ba6439c862608555f78b6` |
| `polyhedra/T7.json` | `examples/T7_integer.json` | `841499290bee0a8d0f8be2503eecdefc0158cff7462e1b9b6d819300853accd2` |
| `polyhedra/ON7.json` | `results/one_concave_polish/oc7_int4.json` | `8088b6445d30e705c77e9ac005d5bdeb4f05e0740768ce0db3ca15df81530800` |

## What was changed in version 1.0.0

- **Coordinates: none.** The vertices are the same integers in the same order.
- **Format.** The files were rewritten in the format of [docs/format.md](docs/format.md): the keys
  `name`, `name_origin`, `description` and `vertex_labels` were added, and the vertex list was renamed
  from `V` to `vertices`.
- **Orientation of the faces of T7 and ON7.** In the source files their faces were listed clockwise
  seen from outside. Here every face of T7 and ON7 is listed in the reverse order, keeping its first
  vertex (`[f[0]] + f[:0:-1]`), so that all four files list faces counterclockwise seen from outside.
  The faces are the same polygons.
- **Name of ON7.** In the working repository this polyhedron is called OC7 (for one concave vertex).
  It was renamed ON7 (one negative-curvature vertex, 7 vertices) to follow the terminology of
  Akitaya et al., who speak of the sign of the curvature of a vertex and use *concave* for face
  angles above 180°.

## What was written anew

- `check.py`, the tests, `tools/polyhedra_md.py`, `tools/unfoldings_md.py` and all documents. The working repository checks the
  same facts with other programs, some of which need NumPy or mpmath and some of which handle only
  convex faces. `check.py` replaces them with one program that needs only the Python standard
  library and handles non-convex faces.
- `tools/unfoldings_svg.py` and the animation it writes. The motion and the colours follow a figure
  of a talk of the authors (41st meeting on the science, mathematics and education of origami,
  Japan Origami Academic Society, 2026-11-14); the colours are those of Mathematica's default
  lighting, tabulated with the Wolfram Language.
- `tools/spin_svg.py` and the animation of the polyhedra turning that it writes, with the same
  colours; a turn takes 12 seconds, as for the polyhedron that turns in the same talk.
- `counting/count.py`, `counting/README.md` and the targets `zdd` and `table` of the Makefile
  (version 1.2.0).

## What was copied in version 1.2.0

- `counting/rotational/` (`field.py`, `polyhedron.py`, `unfolding.py`, `judge.py`) and
  `counting/trees.py` are taken from the program `python/mope_enum/` of the working repository
  (commit `17a93f3f5fd4765ad88de33b6ace638da7fd163b`, 2026-12-18 07:09 +0900), which computed the
  numbers of Table 3 of the paper. The comments were translated into English, the input format was
  changed to that of [docs/format.md](docs/format.md), and the parts that `counting/count.py` does
  not use were removed. The arithmetic and the decisions are unchanged.
- The ZDD program is not copied: `make zdd` fetches CountingNonoverlappingUnfoldings at a fixed
  commit from GitHub.

## What was copied in version 1.3.0

- `search/python/` and `search/cpp/` are taken from `python/` and `cpp/` of the working repository
  (commit `1ba5a26f4f1c09de5e23a0eabb9f545d524f9a51`, 2026-12-19 12:54 +0900): the search of Section 3
  of the paper and every module it imports. The comments and messages were translated into English,
  and `paths.py` points to the places in this repository. Otherwise the code is unchanged, with
  three exceptions: `run.py` reads the graphs and the sets `N` from `search/records/graphs.json`
  (the faces and sets it used before) and its self-test uses the coordinates of `polyhedra/` (the
  expected count for T7 changed from 9 to 14 accordingly); `pick_run.py` and `round_at10.py` write to
  `search/records/`; and `q_integerize.py` reads Q from `polyhedra/Q.json`. `search/cpp/Makefile` was
  written anew with the targets the search needs.
- `search/records/` are taken from `results/negcurv/` of the same commit, with their notes translated:
  `q_run.json`, `CF7_run.json`, `T7_run.json`, `AT10_run.json`, `small_integer.json`, and
  `new/AT10_round.json` and `new/AT10_round.log`. `graphs.json` was written from the files the search
  read. The raw logs of the runs (`runs/negcurv/` of the working repository) are not copied.
- `search/python/negcurv/check_records.py` and `search/README.md` were written for this release.
- ON7 (`polyhedra/ON7.json` and the animations of its edge unfoldings) was removed in version 1.3.0.
  What this file says about ON7 concerns versions 1.0.0 to 1.2.0.

## What was added in version 1.4.0

- `search/python/negcurv/run.py`, `pick_run.py` and `round_ats11.py` (there `round_ast11.py`), the class
  `Stack` of `search/python/acute/lr_stacked.py`, and the records `ATS11_run.json`, `ATS11_round.json` and
  `ATS11_round.log` in `search/records/` are taken from the working repository at the commit above. The
  comments were translated, and the name AST11 was changed to ATS11; `ATS11_round.json` leaves out the
  faces, which are in `graphs.json`. The code for CF7, T7 and AT10 is unchanged. The self-test of
  `run.py` now covers ATS11 too.
- `tools/stacked_check.py` was written for this release. The removal of vertices of degree 3 and the
  separating planes are taken from `python/acute/stacked_check.py` of the working repository; the check of
  every polyhedron on the way with `check.py` is new.

## What was added in version 1.5.0

- `paper/Smallest_Ununfoldable_Polyhedra.pdf`, the paper in English, built on 2026-12-22 from the
  manuscript in the working repository at commit `0561aa3bb3e1f46e5a889080c064ee69fa41a0c8`. SHA-256 of
  the PDF: `bd2983b689a54dc25119cf8bd52a434cb92d1cb130fa7308df4614cd38863228`.
- The programs, the coordinates and the records are those of version 1.4.0.

## What was changed in version 1.5.1

- `paper/Smallest_Ununfoldable_Polyhedra.pdf` was replaced by the revised paper, built on 2026-12-23 from
  the manuscript in the working repository at commit `b5232073ad00ef433d5dde33873f6b8adadffa8f`. SHA-256
  of the PDF: `0aaf3738de12889e3b46168fc38f4472cd14e47d5f94d33c4ac7dc5bdf66f5ff`.
- The programs, the coordinates and the records are those of version 1.4.0.

## What was changed in version 1.6.0

- `paper/Smallest_Ununfoldable_Polyhedra.pdf` was removed. The paper is on arXiv
  ([arXiv:2612.42907](https://arxiv.org/abs/2612.42907)).
- The programs, the coordinates and the records are those of version 1.4.0.

## Agreement with the earlier computations

The numbers that `check.py` reports agree with those recorded in the working repository, which were
obtained with other programs:

- the numbers of edge unfoldings: Q 45, CF7 585, T7 1,488, AT10 131,976, ATS11 495,360, ON7
  585;
- the vertices of negative curvature: Q 2, CF7 3, T7 3, AT10 6, ATS11 7, ON7 1;
- for Q, CF7, T7, AT10 and ATS11, the count of the edge unfoldings without overlap by zero-suppressed
  decision diagrams, with the ZDD code of CountingNonoverlappingUnfoldings (Shiota et al., CCCG
  2025): 0, with the current coordinates of CF7 and T7 and also with those of version 1.1.0;
- for the coordinates of version 1.1.0: for CF7, T7 and ON7, an exact check of every edge
  unfolding; for Q, a check of every edge unfolding in floating point.

`counting/count.py` gives the numbers of MOPUs recorded in the working repository (Q 45, CF7 259,
T7 477, AT10 4,601, ATS11 7,824) and the same counts of zero. Its exact part is taken from the program that
recorded them, so this agreement checks the copy, not the method; `check.py`, which shares no code
with it, is the independent check.

## What was left out

- The raw logs of the search, and the experiments that did not lead to the polyhedra.
- Certificates of overlap. `check.py` recomputes a witness of overlap for every edge unfolding (in
  about two seconds for Q, CF7 and T7, and in minutes for AT10 and ATS11), so nothing needs
  to be stored.
- The paper (its source is on arXiv), and proofs by hand that every edge unfolding of these polyhedra
  overlaps.
