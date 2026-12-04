# The input format

`check.py` reads a polyhedron from a JSON file. The four files in [`polyhedra/`](../polyhedra)
are examples.

## A minimal file

A tetrahedron:

```json
{
  "vertices": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
  "faces": [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]
}
```

```bash
python3 check.py tetrahedron.json
```

It passes the checks of steps 1 to 4, and then reports that 0 of its 16 edge unfoldings were shown
to overlap (exit status 1): a tetrahedron is not ununfoldable.

## Keys

| Key | Required | Meaning |
|---|---|---|
| `vertices` | yes | A list of points. Each point is a list of three coordinates. |
| `faces` | yes | A list of faces. Each face is a list of indices into `vertices` (counted from 0), **counterclockwise seen from outside**. |
| `name` | no | The name used in the report. Default: the file name without `.json`. |
| `vertex_labels` | no | One string for each vertex, used in the report (for example `"a"`). Default: `"0"`, `"1"`, ... When every label is one character, a face is printed as the labels written together (`pab`); otherwise as `(v0,v1,v2)`. |
| `name_origin`, `description` | no | Free text. `check.py` ignores them; `tools/polyhedra_md.py` copies them into [polyhedra.md](polyhedra.md). |

Other keys are ignored.

## Coordinates

Coordinates must be exact. Each one is either

- a JSON integer, such as `7` or `-3`, or
- a string holding an integer or a fraction, such as `"3/2"` or `"-11/4"`.

Floating-point numbers (`0.5`) are rejected, because the checks of steps 1 to 3 are exact: a
coordinate written as `0.1` is not the number 1/10 in binary floating point. Write `"1/10"` instead.
All four polyhedra in this repository have integer coordinates.

## Faces

- A face has at least three vertices and no repeated vertex.
- The vertices of a face must lie in one plane, and the face must be a simple polygon (its boundary
  does not cross itself). It may be non-convex, as is the base of Q. It may not have a straight
  angle: a vertex of a face where the two edges of the face continue in a straight line.
- **Orientation.** List the vertices of every face counterclockwise seen from outside the
  polyhedron (the right-hand rule then gives the outward normal). `check.py` checks this: the faces
  must be oriented consistently (every edge is traversed once in each direction), and the signed
  volume must be positive. If all faces are listed the other way round, the error is
  `the signed volume is not positive`; reverse every face.
- Two faces that share an edge may not lie in one plane. Two faces that do not share an edge may
  not lie in one plane either (the program does not handle that case and says so).

## What is rejected

`check.py` stops with `FAIL` and a reason if the input is not a polyhedron of the kind it checks.
The messages and their meaning:

| Message (beginning) | Meaning |
|---|---|
| `coordinates must be integers or strings` | A floating-point coordinate. |
| `face ... refers to a vertex that does not exist`, `repeats a vertex`, `lies on no face` | An index error in `faces`. |
| `the directed edge ... occurs in two faces` | Two faces traverse an edge in the same direction: inconsistent orientation, or an edge on more than two faces. |
| `the edge ... lies on only one face` | The surface is not closed. |
| `the faces around vertex ... do not form a single cycle` | The surface is not a manifold at that vertex (two cones touching at a point). |
| `V - E + F = ..., not 2` | The surface is not a sphere (for example a torus). |
| `the graph is not 3-connected` | The polyhedron is not topologically convex. |
| `face ... is not planar`, `is not a simple polygon`, `has a straight angle` | A face is not a proper polygon. |
| `the two faces at the edge ... lie in one plane` | Two neighbouring faces should be merged into one face. |
| `the signed volume is not positive` | The faces are listed clockwise seen from outside. |
| `faces ... meet outside the edges and vertices they share` | The surface intersects itself. |

The tests in [`tests/test_check.py`](../tests/test_check.py) include an example of most of these.
