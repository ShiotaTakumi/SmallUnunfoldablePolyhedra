#!/usr/bin/env python3
"""Write an animated SVG of all edge unfoldings of a polyhedron (docs/img/Q_unfoldings.svg).

Usage: python3 tools/unfoldings_svg.py [polyhedra/Q.json] [--cols 9 --rows 5] [-o OUT]
       (or `make figures`, for Q, CF7 and T7)

The picture is an illustration, computed in floating point; the proof that every unfolding overlaps
is check.py. One cell for each spanning tree of the dual graph, in the order of `check.py -v`. In
each cell the closed polyhedron, seen obliquely, opens into its edge unfolding: every face turns
about the edge that joins it to its parent face in the tree, the first face of the file stays in
place, and the view turns until it looks straight down. Then the regions where two faces overlap
turn red, and the unfolding closes again. The animation is written with SVG animation elements
(SMIL), so it plays where scripts do not run, such as in an <img> on GitHub.
"""
import argparse
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import check as C  # noqa: E402

CELL_W, CELL_H = 904 / 9, 105   # size of a cell in pixels (the picture of Q is 9 x 5 cells)
AZ, EL = math.radians(330), 0.7   # direction of the oblique view of the closed polyhedron Q
# For the other polyhedra, the closed polyhedron is seen from the direction of view (a) of its figure
# in the paper (a vector pointing to the viewer; the vertical of the picture is the z-axis). ATS11 is seen
# from another direction, chosen for tools/spin_svg.py.
CLOSED_VIEWS = {
    "CF7": (4988 / 10000, -8639 / 10000, -698 / 10000),
    "T7": (-3542 / 10000, -9152 / 10000, 1923 / 10000),
    "AT10": (-2366 / 10000, -9491 / 10000, -2079 / 10000),
    "ATS11": (6917 / 10000, -6917 / 10000, 2079 / 10000),
}
FILL = 0.92                  # the drawing fills this fraction of its cell
LAST = 0.9                   # the order in which faces are drawn is frozen after this much of the opening
LIGHTEN = 0.35
RED = "#ff0000"
GRID, GRID_WIDTH = "#999999", 1.0   # colour and width (pixels) of the lines between the cells
# Timeline in seconds: closed, opening, open, red appears, red, red goes, closing.
T_CLOSED, T_OPEN, T_HOLD, T_FADE, T_RED, T_CLOSE = 1.0, 3.0, 0.6, 0.4, 3.0, 2.0
N_OPEN, N_CLOSE = 24, 16     # key frames of the opening and of the closing

# Colours of a face lit as by Mathematica's default lighting (Lighting -> Automatic), which is fixed
# to the screen, so the colour depends only on the direction of the face normal on the screen
# (components nx to the right and ny upward, each from -1 to 1). A 25 x 25 grid of RGB colours,
# rows from ny = 1 down to ny = -1, each row from nx = -1 to nx = 1. Tabulated with the Wolfram Language.
MMA_COLORS = (
    "c26847c56b47c97048ce764ad27b4bd6814ddc8850df8e51e59554e89b55eca45fedab66f1b572f1ba78f3c283f2c78af2cd93f0d098efd4a0ecd5a4ead7a9e8d9aee5d9b1e2d9b4e1dbb9"
    "bd6244c26847c56b47c97148cf784bd47d4cd8834ede8b50e29252eda25ef6b372fbbe7ffec88bffce92fdd297f8d197f1cd94f0d29cedd4a1ebd7a8e9d9ade5d8b0e2d9b4e1dbb9ddd9ba"
    "b85d43bc6144c26847c66d47cb7249d17a4bd5804de89659f2a76afbb87dffc58cffd099ffd9a3ffe0abffe4b1ffe7b5ffe6b5fae3b2ebd5a5e9d8ace6d9b0e3dab4e1dbb9dcd9bad9d9bc"
    "b45842b75b42bc6144c26847c66c47d37c4fe4905af0a36cf9b47fffc28fffcf9dffd9a9ffe2b4ffe9bcffeec3fff2c7fff3cafff2c9fbedc5ede1b9e2d9b3e1dbb9dcdabbd9d8bcd6d9c0"
    "ad513fb25641b65a42bb6043cc734edd885aea9a67f4ac7cfcbc8dffc99dffd5aaffdfb6ffe7c0ffefc9fff4d0fff8d5fffad8fffbd9fff8d8f7f2d2e9e5c5dbd9bad8d9bdd5d9c1d1d7c1"
    "a74b3eab4f3fb05441bd6248d27b56e18d60eba074f5b187fcbf98ffcca7ffd8b4ffe2c0ffeacafff1d2fff7d9fffbdffffee3ffffe5fffee5fafae2eff2d9dee1c8d4d8c1d0d7c3cdd5c4"
    "a3493ea54a3ea84b3ec3694fd47e5be09069eaa27ef3b390fac1a0ffcdaeffd9bbffe2c7ffebd1fff2dafff8e1fffde7ffffebffffedffffeefafeecf1f8e7e4eddbcdd5c3cad4c4c8d4c7"
    "9d473ea0483eb05547c36c54d27e5ede9171e7a384efb397f6c0a6fbccb4ffd8c1ffe1ccffe9d6fff1dffff7e6fffcedfffff1fffff4fefff5f8fff4f0faf0e5f2e7d5e3d8c4d2c7c1d0c8"
    "98453e99453eaf564bc16b57cf7d61da9076e3a18aebb19bf1beaaf6cab8fad5c5fedfd0ffe7daffeee3fff4eafff9f1fffdf5fdfff9f9fffaf4fef9edfaf6e3f3efd4e6e2bccdc9bbcdcb"
    "91423e984541ac554dbd6958ca7b65d58d7add9e8de5ad9eebbbadf0c6bbf4d1c8f8dbd3fae3dcfbebe5fcf1edfbf6f3faf9f8f7fcfbf4fdfdeffbfde8f8fadef2f5d2e7eabcd1d3b3c7ca"
    "8a403e954444a7514eb76459c47767ce897cd7998edea89fe4b6aee9c1bcedccc9f0d6d4f2dedef4e5e7f4eceef4f1f5f3f4f9f0f7fdedf8ffe8f7ffe1f4fdd8eef7cce4eebad2dbabc2cb"
    "823d3d904245a04c4eb05f58bc7168c6837ccf948fd6a3a0dcb0afe1bbbce5c6c9e8d0d4ead8deecdfe7ece5eeecebf4ebeef9e9f1fde5f2ffe0f1ffdaeefdd1e9f8c5e0efb3cedda1bac8"
    "7c3b3e8a404598454ca75857b46a67be7c7bc68c8dcd9b9ed3a8add8b4bbdcbfc7dfc8d2e2d1dce3d8e5e4deede3e3f3e2e7f8e0eafcdcebfed8eafed1e7fcc9e2f7bdd9efacc8de9ab5c9"
    "73383d813d4590424c9d4f54a96164b37479bc848bc3939cc9a0abceacb8d2b6c5d5c0d0d8c8dad9d0e3dad6ead9dbf1d8dff6d6e1f9d2e2fbcde2fcc7dffabed9f5b3d0eba1beda8eabc5"
    "6d363e773944863f4b9245519e5760a96a75b17a87b98998bf96a7c4a2b5c8adc1cbb6cccdbfd6cfc6dfcfcce7cfd1edcdd5f2cbd8f6c7d9f8c3d8f8bcd5f5b3cff0a7c5e694b3d387a4c4"
    "66333e6a35417c3b4a863f4f924b599c5e6fa56f81ac7e93b38ba2b897b0bca2bcbfacc7c1b4d1c3bbdac3c1e2c3c6e8c2caedbfccf0bbcdf2b6ccf2afc9efa6c2e999b8df83a2c87e9bc0"
    "66333e66333e6f36477b3b4d843e528f516798627ba0728ca67f9cab8ba9af96b6b3a0c1b5a8cbb6b0d4b7b6dcb6bbe2b5bee6b2c0eaaec1eba9bfeba2bbe798b4e189a7d47b92ba7c95bd"
    "66333e66333e6633446f364a783a4f80435e8a54729264849872949e7ea2a289afa593baa89bc4a9a3cda9a8d4a9addaa7b1dfa4b3e2a0b3e39ab1e292acdd87a3d57c96c6798bb6798eb7"
    "66333e66333e66333e6633476b354c7239557a446782547a89628a8e6f98937aa59684b0998cba9a94c39a99cb9a9ed098a1d595a3d790a2d88aa0d6819ad07a90c57580ad7683af7888b4"
    "66333e66333e66333e66334166334866334d6b395d71436d78517e7e5e8d836a9a8674a6897cb08a83b88a89bf898dc58790c98491cb7e90cb798dc87788bf747cae737aa8747dab7681ae"
    "66333e66333e66333e66333d663342663348663551663961663e6f6c4b7e71578c7461987769a27870ab7876b2777ab7757cba757ebb757eba737ab47172a76f6c9d7172a27378a7747ba9"
    "66333e66333e66333e66333e66333d663341663347663653663b62663f6f67457c694f886b57926d5f9b6e64a16f69a6706ba8706ca86f69a36c62986c60926e689b706d9e7171a17276a6"
    "66333e66333e66333e66333e66333e66333e66333e663344663650663b5f663f6c66427666457e684c8669518c69559069569069558d664b806954886a5a8e6c61946e689b6f6b9d7170a1"
    "66333e66333e66333e66333e66333e66333e66333e66333e66333e663545663955663d6066406966426f664473664573664570664877664a7c674f8369568a6b5b8f6c61946e689b6f6b9c"
    "66333e66333e66333e66333e66333e66333e66333e66333e66333e66333e66364566384b663b54663d5966406266426866457066477466497b664b7f6851856a588c6b5d906c62946e689b"
)


def shade_rgb(nx, ny):
    G = 25
    fx, fy = (nx + 1) / 2 * (G - 1), (1 - ny) / 2 * (G - 1)
    i0 = max(0, min(G - 1, math.floor(fx)))
    j0 = max(0, min(G - 1, math.floor(fy)))
    i1, j1 = min(G - 1, i0 + 1), min(G - 1, j0 + 1)
    ax, ay = fx - i0, fy - j0

    def col(i, j, k):
        at = ((j * G + i) * 3 + k) * 2
        return int(MMA_COLORS[at:at + 2], 16)
    out = []
    for k in range(3):
        v = ((1 - ax) * (1 - ay) * col(i0, j0, k) + ax * (1 - ay) * col(i1, j0, k)
             + (1 - ax) * ay * col(i0, j1, k) + ax * ay * col(i1, j1, k))
        out.append(v + (255 - v) * LIGHTEN)
    return out


def shade_to_white(nx, ny, k):
    """The colour of a face: Mathematica's at k = 0, white at k = 1 (the open unfolding)."""
    return "#%02x%02x%02x" % tuple(round(v + (255 - v) * k) for v in shade_rgb(nx, ny))


# Vectors of floats

def add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def mul(a, s):
    return (a[0] * s, a[1] * s, a[2] * s)


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def norm(a):
    return mul(a, 1 / math.sqrt(dot(a, a)))


def rot(p, o, u, th):
    """The point p turned by th about the line through o with unit direction u (Rodrigues)."""
    v = sub(p, o)
    c, s = math.cos(th), math.sin(th)
    return add(o, add(add(mul(v, c), mul(cross(u, v), s)), mul(u, dot(u, v) * (1 - c))))


def ease(x):
    return x * x * (3 - 2 * x)


def camera(az, el):
    """Orthographic view: c points to the viewer, and a point p is drawn at (p.r, p.up)."""
    c = (math.cos(el) * math.sin(az), -math.cos(el) * math.cos(az), math.sin(el))
    r = (math.cos(az), math.sin(az), 0.0)
    return {"c": c, "r": r, "up": cross(c, r)}


def view_camera(v):
    """Orthographic view from the direction v, with the z-axis upward in the picture."""
    c = norm(v)
    r = norm(cross((0.0, 0.0, 1.0), c))
    return {"c": c, "r": r, "up": cross(c, r)}


def turn_angle(a, b):
    """The angle of the rotation that carries the view a to the view b."""
    tr = sum(dot(a[key], b[key]) for key in ("r", "up", "c"))
    return math.acos(max(-1.0, min(1.0, (tr - 1) / 2)))


def between(a, b, k):
    """The view turned from a towards b by the fraction k of the rotation between them."""
    if k <= 0:
        return a
    if k >= 1:
        return b
    A, B = [a["r"], a["up"], a["c"]], [b["r"], b["up"], b["c"]]

    def m(i, j):
        return B[0][i] * A[0][j] + B[1][i] * A[1][j] + B[2][i] * A[2][j]
    tr = m(0, 0) + m(1, 1) + m(2, 2)
    th = math.acos(max(-1.0, min(1.0, (tr - 1) / 2)))
    u = (m(2, 1) - m(1, 2), m(0, 2) - m(2, 0), m(1, 0) - m(0, 1))
    if math.sqrt(dot(u, u)) < 1e-9:
        return a if k < 0.5 else b
    u = norm(u)
    o = (0.0, 0.0, 0.0)
    return {key: rot(a[key], o, u, th * k) for key in ("r", "up", "c")}


def area(P):
    return sum(P[i][0] * P[(i + 1) % len(P)][1] - P[(i + 1) % len(P)][0] * P[i][1] for i in range(len(P))) / 2


def clip(a, b):
    """Sutherland-Hodgman: the intersection of the convex polygons a and b."""
    if area(a) < 0:
        a = a[::-1]
    if area(b) < 0:
        b = b[::-1]
    return C._clip(a, b)


class Cell:
    def __init__(self, P, faces, tree, cw, ch, c0):
        self.P, self.faces = P, faces
        n = len(P.F)
        adj = {i: [] for i in range(n)}
        for k in tree:
            f, g, e = P.dual[k]
            adj[f].append((g, e))
            adj[g].append((f, e))
        self.parent, self.hinge = [-1] * n, [None] * n
        seen, stack = {0}, [0]
        while stack:
            g = stack.pop()
            for f, (u, v) in adj[g]:
                if f in seen:
                    continue
                seen.add(f)
                stack.append(f)
                self.parent[f] = g
                o, d = faces[f]["V"][u], norm(sub(faces[f]["V"][v], faces[f]["V"][u]))
                nf, ng = faces[f]["n"], faces[g]["n"]
                self.hinge[f] = (o, d, math.atan2(dot(d, cross(nf, ng)), dot(nf, ng)))
        flat = [self.place(i, 1)[0] for i in range(n)]
        # The open unfolding lies in the plane of the first face, and is seen from the side of that plane
        # nearer to the view of the closed polyhedron; the picture is turned in that plane so that the
        # unfolding is drawn as large as possible.
        best = None
        c = faces[0]["n"] if dot(faces[0]["n"], c0["c"]) > 0 else mul(faces[0]["n"], -1)
        e1 = cross((0.0, 0.0, 1.0), c)
        e1 = norm(e1) if dot(e1, e1) > 1e-18 else (1.0, 0.0, 0.0)
        e2 = cross(c, e1)
        for deg in range(0, 180, 3):
            a = math.radians(deg)
            r = add(mul(e1, math.cos(a)), mul(e2, math.sin(a)))
            up = cross(c, r)
            xs = [dot(p, r) for Pf in flat for p in Pf]
            ys = [dot(p, up) for Pf in flat for p in Pf]
            S = FILL * min(cw / (max(xs) - min(xs)), ch / (max(ys) - min(ys)))
            if best is None or S > best["S"]:
                best = {"S": S, "cam": {"r": r, "up": up, "c": c},
                        "x": (max(xs) + min(xs)) / 2, "y": (max(ys) + min(ys)) / 2}
        # Of the two pictures turned by 180 degrees from each other, take the one that the view of the
        # closed polyhedron reaches by the smaller rotation.
        cam = best["cam"]
        flip = {"r": mul(cam["r"], -1), "up": mul(cam["up"], -1), "c": cam["c"]}
        if turn_angle(c0, flip) < turn_angle(c0, cam):
            best = {"S": best["S"], "cam": flip, "x": -best["x"], "y": -best["y"]}
        self.view = best
        # Regions of overlap in the open unfolding: every triangle of a face against every triangle of
        # another face (a non-convex face is cut into the triangles of check.py).
        cam = best["cam"]
        xy = [[(dot(p, cam["r"]), dot(p, cam["up"])) for p in Pf] for Pf in flat]
        pieces = [[[xy[i][j] for j in t] for t in P.triangles[i]] for i in range(n)]
        self.parts = []
        for i in range(n):
            for j in range(i + 1, n):
                for a in pieces[i]:
                    for b in pieces[j]:
                        o = clip(a, b)
                        if len(o) >= 3 and abs(area(o)) > 1e-7:
                            self.parts.append(o)

    def place(self, i, k):
        pts, n = self.faces[i]["pts"], self.faces[i]["n"]
        j = i
        while self.parent[j] >= 0:
            o, d, th = self.hinge[j]
            pts = [rot(p, o, d, th * k) for p in pts]
            n = rot(n, (0.0, 0.0, 0.0), d, th * k)
            j = self.parent[j]
        return pts, n


UNIT = 10                    # the SVG is written in tenths of a pixel, so that coordinates are integers


def fmt(x):
    return str(round(x * UNIT))


def cell_svg(P, faces, tree, idx, c0, S0, keys, key_times, total):
    """The parts of the SVG for one edge unfolding, in coordinates relative to the centre of its cell:
    (definitions of the animated faces, the faces drawn back to front, the regions of overlap)."""
    cw, ch = CELL_W, CELL_H
    cell = Cell(P, faces, tree, cw, ch, c0)
    frames = {}
    for k in sorted({k for _, k in keys}):
        cam = between(c0, cell.view["cam"], k)
        placed = [cell.place(i, k) for i in range(len(P.F))]
        # The scale goes from that of the closed polyhedron to that of the open unfolding, but never
        # so far that the drawing leaves its cell (while the view turns it can be wider than both);
        # the drawing is kept in the middle of its cell.
        xs = [dot(p, cam["r"]) for pts, _ in placed for p in pts]
        ys = [dot(p, cam["up"]) for pts, _ in placed for p in pts]
        S = min(S0 + (cell.view["S"] - S0) * k,
                FILL * min(cw / (max(xs) - min(xs)), ch / (max(ys) - min(ys))))
        ox, oy = -S * (max(xs) + min(xs)) / 2, S * (max(ys) + min(ys)) / 2
        kd = min(k, LAST)
        dc = between(c0, cell.view["cam"], kd)["c"]
        items = []
        for i in range(len(P.F)):
            pts, n = placed[i]
            if dot(n, cam["c"]) < 0:
                n = mul(n, -1)
            d = cell.place(i, kd)[0]
            depth = sum(dot(p, dc) for p in d) / len(d)
            points = " ".join("%s,%s" % (fmt(ox + S * dot(p, cam["r"])), fmt(oy - S * dot(p, cam["up"])))
                              for p in pts)
            items.append((depth, i, points, shade_to_white(dot(n, cam["r"]), dot(n, cam["up"]), k)))
        frames[k] = ({i: (pts, fill) for _, i, pts, fill in items}, tuple(i for _, i, _, _ in sorted(items)))
        if k == 1:
            S1, ox1, oy1 = S, ox, oy
    defs = []
    for i in range(len(P.F)):
        pv = ";".join(frames[k][0][i][0] for _, k in keys)
        fv = ";".join(frames[k][0][i][1] for _, k in keys)
        defs.append('<polygon id="c%df%d" points="%s" fill="%s">'
                    '<animate attributeName="points" dur="%gs" repeatCount="indefinite" keyTimes="%s" values="%s"/>'
                    '<animate attributeName="fill" dur="%gs" repeatCount="indefinite" keyTimes="%s" values="%s"/>'
                    '</polygon>' % (idx, i, frames[0.0][0][i][0], frames[0.0][0][i][1],
                                    total, key_times, pv, total, key_times, fv))
    # The faces are drawn back to front. The order can change while the view turns; for each order
    # there is a group of references to the faces, shown only while that order holds.
    orders = [frames[k][1] for _, k in keys]
    distinct = []
    for o in orders:
        if o not in distinct:
            distinct.append(o)
    body = []
    for o in distinct:
        uses = "".join('<use href="#c%df%d"/>' % (idx, i) for i in o)
        if len(distinct) == 1:
            body.append(uses)
        else:
            vis = ";".join("visible" if x == o else "hidden" for x in orders)
            body.append('<g>%s<animate attributeName="visibility" calcMode="discrete" dur="%gs" '
                        'repeatCount="indefinite" keyTimes="%s" values="%s"/></g>' % (uses, total, key_times, vis))
    red = ['<polygon points="%s"/>' % " ".join("%s,%s" % (fmt(ox1 + S1 * x), fmt(oy1 - S1 * y)) for x, y in o)
           for o in cell.parts]
    return "".join(defs), "".join(body), "".join(red)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("file", nargs="?", default=os.path.join(ROOT, "polyhedra", "Q.json"))
    ap.add_argument("--cols", type=int, default=9, help="cells in a row (default 9)")
    ap.add_argument("--rows", type=int, default=5, help="rows of cells on a page (default 5)")
    ap.add_argument("-o", "--out", help="the file if there is one page, else the directory of the pages "
                                        "(default: docs/img/<name>_unfoldings.svg or docs/img/<name>_unfoldings/)")
    args = ap.parse_args()

    P = C.Polyhedron.load(args.file)
    C.check_combinatorics(P)
    C.check_faces(P)
    V = [tuple(float(x) for x in p) for p in P.V]
    faces = [{"pts": [V[v] for v in f], "V": V, "n": norm(tuple(float(x) for x in P.normal[i]))}
             for i, f in enumerate(P.F)]
    trees = C.spanning_trees(len(P.F), P.dual)
    per_page = args.cols * args.rows
    pages = -(-len(trees) // per_page)
    c0 = view_camera(CLOSED_VIEWS[P.name]) if P.name in CLOSED_VIEWS else camera(AZ, EL)
    xs, ys = [dot(p, c0["r"]) for p in V], [dot(p, c0["up"]) for p in V]
    S0 = FILL * min(CELL_W / (max(xs) - min(xs)), CELL_H / (max(ys) - min(ys)))

    # Key frames: (time in seconds, k), where k = 0 is closed and k = 1 is open.
    t_open = T_CLOSED
    t_red = t_open + T_OPEN + T_HOLD
    t_close = t_red + T_FADE + T_RED + T_FADE
    total = t_close + T_CLOSE
    keys = [(0.0, 0.0)]
    keys += [(t_open + T_OPEN * j / N_OPEN, ease(j / N_OPEN)) for j in range(N_OPEN + 1)]
    keys += [(t_close + T_CLOSE * j / N_CLOSE, ease(1 - j / N_CLOSE)) for j in range(N_CLOSE + 1)]
    key_times = ";".join("%.4f" % (t / total) for t, _ in keys)
    rt = [0, t_red, t_red + T_FADE, t_close - T_FADE, t_close, total]

    if pages == 1:
        paths = [args.out or os.path.join(ROOT, "docs", "img", "%s_unfoldings.svg" % P.name)]
    else:
        folder = args.out or os.path.join(ROOT, "docs", "img", "%s_unfoldings" % P.name)
        paths = [os.path.join(folder, "%02d.svg" % (p + 1)) for p in range(pages)]
    for page, path in enumerate(paths):
        first = page * per_page
        here = trees[first:first + per_page]
        cols = args.cols
        rows = -(-len(here) // cols)
        W, H = cols * CELL_W, rows * CELL_H
        defs, body, red = [], [], []
        for j, tree in enumerate(here):
            d, b, r = cell_svg(P, faces, tree, j, c0, S0, keys, key_times, total)
            move = 'transform="translate(%s,%s)"' % (fmt((j % cols + 0.5) * CELL_W), fmt((j // cols + 0.5) * CELL_H))
            defs.append(d)
            body.append("<g %s>%s</g>" % (move, b))
            if r:
                red.append("<g %s>%s</g>" % (move, r))
        # The grid: the lines between the cells and a frame around them.
        half = GRID_WIDTH / 2
        grid = ['<line x1="%s" y1="0" x2="%s" y2="%s"/>' % (fmt(c * CELL_W), fmt(c * CELL_W), fmt(H)) for c in range(1, cols)]
        grid += ['<line x1="0" y1="%s" x2="%s" y2="%s"/>' % (fmt(r * CELL_H), fmt(W), fmt(r * CELL_H)) for r in range(1, rows)]
        grid.append('<rect x="%s" y="%s" width="%s" height="%s" fill="none"/>'
                    % (fmt(half), fmt(half), fmt(W - 2 * half), fmt(H - 2 * half)))
        if pages == 1:
            title = "The %d edge unfoldings of %s" % (len(trees), P.name)
        else:
            title = "Edge unfoldings %d to %d of the %d of %s (page %d of %d)" % (
                first + 1, first + len(here), len(trees), P.name, page + 1, pages)
        svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %s %s" width="%d" height="%d">'
               % (fmt(W), fmt(H), round(W), round(H)),
               "<title>%s, in the order of check.py -v; red: where two faces overlap</title>" % title,
               '<rect width="100%" height="100%" fill="#ffffff"/>',
               '<defs><g stroke="#000000" stroke-width="%g" stroke-linejoin="round">' % (0.7 * UNIT), *defs, '</g></defs>',
               '<g stroke="#000000" stroke-width="%g" stroke-linejoin="round">' % (0.7 * UNIT), *body, '</g>',
               '<g fill="%s" stroke="%s" stroke-width="%g" stroke-linejoin="round" opacity="0">' % (RED, RED, 1.5 * UNIT),
               '<animate attributeName="opacity" dur="%gs" repeatCount="indefinite" keyTimes="%s" values="0;0;1;1;0;0"/>'
               % (total, ";".join("%.4f" % (t / total) for t in rt)),
               *red, '</g>',
               '<g stroke="%s" stroke-width="%g">' % (GRID, GRID_WIDTH * UNIT), *grid, '</g>', '</svg>']
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("\n".join(svg) + "\n")
    size = sum(os.path.getsize(p) for p in paths)
    where = os.path.relpath(paths[0]) if pages == 1 else os.path.relpath(os.path.dirname(paths[0])) + "/"
    print("%s: %d edge unfoldings on %d page%s, %.1f MB" % (where, len(trees), pages, "" if pages == 1 else "s", size / 1e6))


if __name__ == "__main__":
    main()
