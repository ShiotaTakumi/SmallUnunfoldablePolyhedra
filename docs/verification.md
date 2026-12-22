# How `check.py` checks a polyhedron

`check.py` takes the integer (or rational) coordinates of a polyhedron and decides two things:

1. the input is a topologically convex polyhedron (steps 1 to 3, exact), and
2. every edge unfolding of it overlaps (step 5, exact rationals and interval arithmetic).

Step 4 reports the angle sums at the vertices; it is not needed for 1 and 2. This page explains each
step, what is exact and what is not, and what one has to trust.

## Definitions

- A **polyhedron** here is a closed surface in space made of finitely many planar simple polygons,
  its **faces**, such that two faces meet in a common edge, in a common vertex, or not at all, and
  the surface is a topological sphere. Faces need not be convex.
- A polyhedron is **topologically convex** if its graph (its vertices and edges) is the graph of a
  convex polyhedron. By Steinitz's theorem this holds exactly when the graph is planar and
  3-connected.
- An **edge unfolding** cuts the surface along the edges of a spanning tree T of its graph and lays
  the faces flat in the plane, joined along the edges not in T. The edges not in T correspond to a
  spanning tree of the **dual graph** (one node per face, one link per edge of the polyhedron,
  joining the two faces on it). This is a one-to-one correspondence, so the edge unfoldings are
  counted and enumerated as the spanning trees of the dual graph.
- An edge unfolding **overlaps** if two distinct faces have intersecting interiors in the plane.
  Faces that only touch along their boundaries do not overlap.
- A polyhedron is **ununfoldable** if every edge unfolding of it overlaps.
- The **curvature** of a vertex is 2π minus the sum of the face angles at it. A vertex has
  **negative curvature** if that sum exceeds 2π.

## The arithmetic

- **Exact:** Python's `fractions.Fraction`. Steps 1 to 3 use only these, so they have no rounding at
  all.
- **Intervals:** an interval is a pair of integers scaled by 2^160. Every operation rounds the lower
  end down and the upper end up, so the true real number always lies in the interval. Square roots
  use `math.isqrt`. Arctangent uses three halvings of the argument,
  arctan x = 2 arctan(x / (1 + √(1 + x²))), and then the alternating series, with the first
  omitted term added to both ends as a bound on the remainder. π comes from Machin's formula,
  π = 16 arctan(1/5) − 4 arctan(1/239), computed the same way. For the five polyhedra, the angle
  sums are known to within 10^-43 and the coordinates of the unfolded vertices to within 10^-36
  (`check.py` prints the widest of the latter as `widest interval`: from 6.6 × 10^-45 for Q to
  5.7 × 10^-37 for AT10).
- **Floating point** is used only to look for candidate points of overlap in step 5. It never
  decides anything: every candidate is checked again with intervals, and a candidate that fails is
  simply not used.

## Step 1: combinatorics (exact)

- Every face has at least 3 vertices, no repeated vertex, and every vertex lies on a face.
- Every edge is traversed exactly once in each direction by the faces. So every edge lies on exactly
  two faces, the faces are oriented consistently, and between two vertices there is at most one edge.
- Around every vertex, the faces form a single cycle (the surface is a manifold at the vertex).
- The surface is connected and V − E + F = 2, so it is a sphere.
- Removing any two vertices leaves the graph connected: the graph is 3-connected.

The graph of a surface that is a sphere is planar. With 3-connectivity, Steinitz's theorem says that
the graph is the graph of a convex polyhedron: the polyhedron is topologically convex (once steps 2
and 3 show that the surface really is a polyhedron).

## Step 2: faces (exact)

- The normal of every face is computed by Newell's formula, and every vertex of the face is checked
  to lie in the plane through the first vertex with that normal.
- The face is projected to the coordinate plane that drops the largest component of the normal.
  There it is checked to be a simple polygon (no two non-adjacent edges meet) with no straight angle
  (no three consecutive vertices on a line).
- The face is cut into triangles by ear clipping, in exact arithmetic. The triangles are used in
  steps 3 and 5; a non-convex face (the base of Q) needs no special treatment.
- The two faces at every edge are not in one plane.

## Step 3: embedding (exact)

- **Orientation.** The signed volume, the sum of det(p0, pk, pk+1) / 6 over the triangles of a fan of
  every face, must be positive. Since step 1 made the orientation consistent, this says that every
  face is listed counterclockwise seen from outside. The angle computation of step 4 and the
  unfolding of step 5 rely on this.
- **No self-intersection.** For every pair of faces, and every pair of their triangles, the
  intersection of the two triangles is computed: both lie on the line where the two planes meet, so
  the intersection is the overlap of two segments on that line. It must lie in an edge or a vertex
  that the two faces share. Faces in parallel planes cannot meet. Two faces in one plane are
  rejected as a case the program does not handle (it does not occur in the five polyhedra).

After steps 1 to 3, the faces form a sphere embedded in space: a polyhedron, and a topologically
convex one.

## Step 4: angle sums (interval arithmetic)

At a corner of a face with edge vectors u (to the previous vertex) and w (to the next one), and with
n the outward normal of the face, let c = u·w and s = (w × u)·n; both are exact rationals. The face
angle θ in (0, 2π) has cos θ = c / (|u||w|) and sin θ = s / (|u||w||n|). The sign of s tells
whether θ is below or above π, the sign of c whether it is below or above π/2, and
|tan θ| = |s| / (|c||n|) is computed with intervals and passed to one arctangent. The sum at each vertex is compared with 2π, and the vertex is reported as having
positive or negative curvature, or as `undecided` if the interval contains 2π (this does not happen
for the five polyhedra).

**Note on forests.** Some definitions of edge unfolding allow cutting along any set of edges that
leaves the surface in one piece that can be laid flat, not only along a spanning tree. Such a set is
a forest, since a cycle of cuts would cut the sphere in two. A vertex that is not cut must have
curvature 0, and around each tree of the forest the curvatures of its vertices must sum to a
multiple of 2π, or the surface could not close up in the plane around the hole left by that tree.
`check.py` checks with intervals that no nonempty proper set of vertices has curvatures summing to a
multiple of 2π (the sum over all vertices is 4π). If that holds, as it does for the five polyhedra,
every such forest is a spanning tree, so the result of step 5 holds under either definition. This is
reported as a note; it is not one of the checks.

## Step 5: every edge unfolding (exact rationals and interval arithmetic)

- **Enumeration.** The spanning trees of the dual graph are enumerated by backtracking: each link
  of the dual graph is taken or not, and a link is taken only if it joins two different components.
  Every tree is produced exactly once. Their number is compared with the number given by the
  matrix-tree theorem (a determinant of the Laplacian, computed exactly), so none is missed.
- **Laying out a face.** Every face gets coordinates in its own plane: with p0 the first vertex,
  e the first edge and n the normal, a vertex p has coordinates
  ((p − p0)·e / |e|, (e × (p − p0))·n / (|e||n|)). This needs only square roots, and it keeps the
  face counterclockwise.
- **Unfolding.** Starting from the first face, every face is placed next to its parent in the tree
  by the rotation and translation that carry the shared edge onto the shared edge. The cosine and
  sine of the rotation are the dot and cross products of the two copies of the edge vector divided
  by the squared edge length, which is an exact rational. No trigonometric function is needed.
- **Witness of overlap.** For every pair of distinct faces, every triangle of one is clipped with
  every triangle of the other in floating point, and the centroids of the largest common regions
  are taken as candidates. A candidate is turned into an exact rational point w and checked with
  intervals: for each of the two triangles, the three orientation determinants of w against its
  edges must have positive lower bounds. Then w lies strictly inside a triangle of one face and
  strictly inside a triangle of the other, hence in the interiors of both faces, and the unfolding
  overlaps.

Since every interval contains the true value, a positive lower bound proves that the true value is
positive. So a verified witness proves that the true unfolding overlaps. When no witness is found
for some unfolding, `check.py` reports that unfolding as `not shown` and the polyhedron fails; that
does not prove that the unfolding is free of overlap (the program never claims that).

With `-v`, `check.py` prints one line per edge unfolding: the edges of the polyhedron along which the
faces stay joined (the links of the dual spanning tree), the two faces that overlap, and the witness
point, rounded, in the plane of the unfolding (the first face of the file is laid out in its own
coordinates as above).

## Stacked polyhedra

[`tools/stacked_check.py`](../tools/stacked_check.py) checks that ATS11 is stacked: made from a
tetrahedron by gluing tetrahedra to it, one at a time, each to one triangular face of what is there and
sharing nothing else with it. It uses rational arithmetic only.

- **Graph.** Vertices of degree 3 are removed one after another, their three faces becoming one, until
  a tetrahedron is left. Each removed vertex, with its three neighbours at that moment, is a
  tetrahedron. For AT10 this stops at 8 faces, so AT10 is not stacked.
- **Side.** Each of these tetrahedra lies on the outer side of the face it is glued to.
- **The polyhedra on the way.** Each of the polyhedra from the first tetrahedron to the whole passes
  steps 1 to 3 above. So when a tetrahedron T is glued to the face f of P, giving R, a point that P and T
  shared outside f would lie on two faces of R, one from P and one from T; these meet only in edges and
  vertices that they share, and those lie on f. Hence P and T share f and nothing else.
- As a cross-check, the program also finds that the interiors of the tetrahedra are pairwise disjoint
  and that their volumes add up to the volume of the polyhedron.

## What has to be trusted

- Python's integers and `fractions.Fraction`, and the code of `check.py` (about 800 lines, standard
  library only). Floating point decides nothing.
- The mathematical facts used: Steinitz's theorem, the one-to-one correspondence between edge
  unfoldings and spanning trees of the dual graph, the matrix-tree theorem, and, for the note on
  forests only, the condition on curvatures around a hole.

The tests (`make test`, [`tests/test_check.py`](../tests/test_check.py)) check that

- the five polyhedra give the expected numbers of vertices, edges, faces, spanning trees and
  vertices of negative curvature, and every unfolding overlaps (for AT10 and ATS11 the tests stop before
  the edge unfoldings, which `make check` checks, and check instead that every face angle is acute);
- ATS11 is stacked, and AT10, the octahedron, the cube and a tetrahedron with a dent are not;
- polyhedra that do have edge unfoldings without overlap are not reported as overlapping: the
  tetrahedron, the cube and the octahedron (0 of 16, 384 and 384), and Q with its apex raised from
  height 1 to height 3 (some but not all of its 45 unfoldings);
- invalid inputs are rejected: faces listed clockwise, an apex below the base, a non-planar face, a
  self-intersecting octahedron, a graph that is not 3-connected, an open surface, a straight angle,
  floating-point coordinates;
- the interval arithmetic gives π, √2, arctangents and a right angle correctly, and the matrix-tree
  theorem gives 16 for the complete graph on four nodes.

## Limits

- Faces with holes cannot be written in the input format, and two faces in one plane are not
  handled.
- The number of spanning trees grows quickly with the size of the polyhedron. Here each unfolding
  takes about half a millisecond, so tens of thousands of unfoldings take seconds. For much larger
  polyhedra, counting with zero-suppressed decision diagrams, as in the method of Shiota et al.
  (CCCG 2025), is the practical way.
- `check.py` proves overlap; it does not prove that an unfolding does not overlap.
