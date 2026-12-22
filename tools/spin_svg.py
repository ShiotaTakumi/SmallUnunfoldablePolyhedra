#!/usr/bin/env python3
"""Write an animated SVG of the polyhedra turning about a vertical axis (docs/img/polyhedra_turning.svg).

Usage: python3 tools/spin_svg.py [-o OUT]   (or `make figures`)

The picture is an illustration, computed in floating point. Each polyhedron starts from the direction
of view of its picture in tools/unfoldings_svg.py and turns once about the vertical line through the
middle of its bounding box. A face turned away from the viewer is hidden behind the faces turned
towards the viewer, because the surface is closed; it is drawn first. The faces turned towards the
viewer are drawn back to front: wherever two of them overlap on the screen, the one nearer to the
viewer at a point of the overlap is drawn later (a non-convex face is cut into the triangles of
check.py for this test). For the five polyhedra this order never depends on the point and never has
a cycle at the key frames; the program stops if it does. The animation is written with SVG animation
elements (SMIL), so it plays where scripts do not run, such as in an <img> on GitHub.
"""
import argparse
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import check as C  # noqa: E402
import unfoldings_svg as U  # noqa: E402

PERIOD = 12.0          # seconds for one turn (as the polyhedron that turns in the authors' talk)
N = 180                # key frames in one turn (2 degrees apart)
CELL_W = 904 / len(C.EXAMPLES)   # width of the cell of one polyhedron, in pixels
DRAW_H = 200           # height of the part of a cell where the polyhedron is drawn
LABEL_H = 48           # height of the part of a cell with its name
FILL = 0.9             # the drawing fills this fraction of its part of the cell, in every frame
STROKE = 1.2           # width of the edges, in pixels


def start_view(name):
    """Azimuth and elevation of the first frame: the view of tools/unfoldings_svg.py."""
    if name in U.CLOSED_VIEWS:
        c = U.norm(U.CLOSED_VIEWS[name])
        return math.atan2(c[0], -c[1]), math.asin(c[2])
    return U.AZ, U.EL


def frames(P):
    """For every key frame, the points on the screen and the colour of each face, and the order in which
    the faces are drawn."""
    V = [tuple(float(x) for x in p) for p in P.V]
    mid = tuple((max(p[k] for p in V) + min(p[k] for p in V)) / 2 for k in range(3))
    V = [U.sub(p, mid) for p in V]
    F = P.F
    nrm = [U.norm(tuple(float(x) for x in P.normal[i])) for i in range(len(F))]
    diam = max(math.sqrt(U.dot(U.sub(a, b), U.sub(a, b))) for a in V for b in V)
    az0, el = start_view(P.name)
    out = []
    for k in range(N):
        cam = U.camera(az0 + 2 * math.pi * k / N, el)
        c, r, up = cam["c"], cam["r"], cam["up"]
        xy = [[(U.dot(V[v], r), U.dot(V[v], up)) for v in f] for f in F]
        depth = [sum(U.dot(V[v], c) for v in f) / len(f) for f in F]
        fills = []
        for i in range(len(F)):
            n = nrm[i] if U.dot(nrm[i], c) >= 0 else U.mul(nrm[i], -1)
            fills.append(U.shade_to_white(U.dot(n, r), U.dot(n, up), 0))
        front = [i for i in range(len(F)) if U.dot(nrm[i], c) > 1e-9]
        back = sorted((i for i in range(len(F)) if i not in front), key=lambda i: depth[i])

        def height(i, x, y):
            n = nrm[i]
            return (U.dot(n, V[F[i][0]]) - x * U.dot(n, r) - y * U.dot(n, up)) / U.dot(n, c)
        behind = {i: [] for i in front}
        wait = {i: 0 for i in front}
        for ai, a in enumerate(front):
            for b in front[ai + 1:]:
                seen = set()
                for ta in P.triangles[a]:
                    for tb in P.triangles[b]:
                        o = U.clip([xy[a][j] for j in ta], [xy[b][j] for j in tb])
                        if len(o) >= 3 and abs(U.area(o)) > 1e-9 * diam * diam:
                            x = sum(p[0] for p in o) / len(o)
                            y = sum(p[1] for p in o) / len(o)
                            seen.add((a, b) if height(a, x, y) < height(b, x, y) else (b, a))
                if len(seen) > 1:
                    sys.exit("%s: faces %d and %d are in front of each other at different points (frame %d)"
                             % (P.name, a, b, k))
                for lo, hi in seen:
                    behind[lo].append(hi)
                    wait[hi] += 1
        # Back to front; of the faces that may come next, the farthest by the depth of its centroid.
        order, ready = list(back), [i for i in front if wait[i] == 0]
        while ready:
            ready.sort(key=lambda i: -depth[i])
            i = ready.pop()
            order.append(i)
            for j in behind[i]:
                wait[j] -= 1
                if wait[j] == 0:
                    ready.append(j)
        if len(order) < len(F):
            sys.exit("%s: the faces in front of each other form a cycle (frame %d)" % (P.name, k))
        out.append({"xy": xy, "fill": fills, "order": tuple(order)})
    return out


def polyhedron_svg(P, j, fr):
    """The parts of the SVG for the polyhedron in cell j, in coordinates relative to the cell."""
    half_w = max(abs(x) for f in fr for face in f["xy"] for x, _ in face)
    ys = [y for f in fr for face in f["xy"] for _, y in face]
    S = FILL * min(CELL_W / 2 / half_w, DRAW_H / (max(ys) - min(ys)))
    ox, oy = CELL_W / 2, DRAW_H / 2 + S * (max(ys) + min(ys)) / 2
    times = ";".join("%.4f" % (k / N) for k in range(N + 1))
    loop = fr + fr[:1]
    defs = []
    for i in range(len(P.F)):
        pts = ["%s" % " ".join("%s,%s" % (U.fmt(ox + S * x), U.fmt(oy - S * y)) for x, y in f["xy"][i]) for f in loop]
        fills = [f["fill"][i] for f in loop]
        defs.append('<polygon id="s%df%d" points="%s" fill="%s">'
                    '<animate attributeName="points" dur="%gs" repeatCount="indefinite" keyTimes="%s" values="%s"/>'
                    '<animate attributeName="fill" dur="%gs" repeatCount="indefinite" keyTimes="%s" values="%s"/>'
                    '</polygon>' % (j, i, pts[0], fills[0], PERIOD, times, ";".join(pts), PERIOD, times, ";".join(fills)))
    # For each order in which the faces are drawn, a group of references to the faces, shown only while
    # that order holds.
    orders = [f["order"] for f in loop]
    distinct = []
    for o in orders:
        if o not in distinct:
            distinct.append(o)
    body = []
    for o in distinct:
        uses = "".join('<use href="#s%df%d"/>' % (j, i) for i in o)
        vis = ";".join("visible" if x == o else "hidden" for x in orders)
        body.append('<g>%s<animate attributeName="visibility" calcMode="discrete" dur="%gs" '
                    'repeatCount="indefinite" keyTimes="%s" values="%s"/></g>' % (uses, PERIOD, times, vis))
    return "".join(defs), "".join(body), len(distinct)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("-o", "--out", default=os.path.join(ROOT, "docs", "img", "polyhedra_turning.svg"))
    args = ap.parse_args()
    W, H = len(C.EXAMPLES) * CELL_W, DRAW_H + LABEL_H
    defs, body, labels = [], [], []
    for j, name in enumerate(C.EXAMPLES):
        P = C.Polyhedron.load(os.path.join(ROOT, "polyhedra", name + ".json"))
        C.check_combinatorics(P)
        C.check_faces(P)
        d, b, n_orders = polyhedron_svg(P, j, frames(P))
        move = 'transform="translate(%s,0)"' % U.fmt(j * CELL_W)
        defs.append("<g %s>%s</g>" % (move, d))
        body.append("<g %s>%s</g>" % (move, b))
        cx = U.fmt((j + 0.5) * CELL_W)
        labels.append('<text x="%s" y="%s" font-size="%g" font-weight="bold">%s</text>'
                      % (cx, U.fmt(DRAW_H + 18), 17 * U.UNIT, name))
        labels.append('<text x="%s" y="%s" font-size="%g" fill="#444444">%d vertices, %d faces</text>'
                      % (cx, U.fmt(DRAW_H + 38), 13 * U.UNIT, len(P.V), len(P.F)))
        print("%s: %d orders of the faces in one turn" % (name, n_orders))
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %s %s" width="%d" height="%d">'
           % (U.fmt(W), U.fmt(H), round(W), round(H)),
           "<title>The polyhedra %s, each turning about a vertical axis</title>" % (", ".join(C.EXAMPLES[:-1]) + " and " + C.EXAMPLES[-1]),
           '<rect width="100%" height="100%" fill="#ffffff"/>',
           '<defs><g stroke="#000000" stroke-width="%g" stroke-linejoin="round">' % (STROKE * U.UNIT), *defs, '</g></defs>',
           '<g stroke="#000000" stroke-width="%g" stroke-linejoin="round">' % (STROKE * U.UNIT), *body, '</g>',
           '<g font-family="Helvetica, Arial, sans-serif" text-anchor="middle">', *labels, '</g>', '</svg>']
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        fh.write("\n".join(svg) + "\n")
    print("%s: %.2f MB" % (C.shown_path(args.out), os.path.getsize(args.out) / 1e6))


if __name__ == "__main__":
    main()
