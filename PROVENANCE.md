# Provenance

The four polyhedra were found and checked in a private working repository of the authors. Their
coordinates were copied from there; everything else in this repository was written for this
release.

## Source of the coordinates

Private repository `UnunfoldablePolyhedra`, commit `fa7e7e8b2c5f780e995118b08f5c75a13248f211`
(2026-11-29 20:37 +0900). The commit dates of a private repository cannot be checked from outside;
the public record starts with the first commit of this repository and its releases.

| Here | Taken from | SHA-256 of the source file |
|---|---|---|
| `polyhedra/Q.json` | `examples/Q_integer.json` | `023d2edc748d1e99719bbfb6b94a642822b3367481280dc977bc463d3e72e990` |
| `polyhedra/CF7.json` | `examples/CF7_integer.json` | `16579ce0bc2e7b15c8c3b79fba98a5313297f1f27c9ba6439c862608555f78b6` |
| `polyhedra/T7.json` | `examples/T7_integer.json` | `841499290bee0a8d0f8be2503eecdefc0158cff7462e1b9b6d819300853accd2` |
| `polyhedra/ON7.json` | `results/one_concave_polish/oc7_int4.json` | `8088b6445d30e705c77e9ac005d5bdeb4f05e0740768ce0db3ca15df81530800` |

## What was changed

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
- `tools/spin_svg.py` and the animation of the four polyhedra turning that it writes, with the same
  colours; a turn takes 12 seconds, as for the polyhedron that turns in the same talk.

## Agreement with the earlier computations

The numbers that `check.py` reports agree with those recorded in the working repository, which were
obtained with other programs:

- the numbers of edge unfoldings: Q 45, CF7 585, T7 1,488, ON7 585;
- for Q, CF7 and T7, the count of the edge unfoldings without overlap by zero-suppressed decision
  diagrams, with the ZDD code of CountingNonoverlappingUnfoldings (Shiota et al., CCCG 2025): 0;
- for CF7, T7 and ON7, an exact check of every edge unfolding; for Q, a check of every edge
  unfolding in floating point;
- the vertices of negative curvature: Q 2, CF7 3, T7 3, ON7 1.

## What was left out

- The search programs that found the polyhedra, their logs, and the experiments that did not lead
  to the four polyhedra.
- Certificates of overlap. `check.py` recomputes a witness of overlap for every edge unfolding in
  about a second, so nothing needs to be stored.
- The manuscript of the paper, and the proofs that can be followed by hand. They will appear with
  the paper.
