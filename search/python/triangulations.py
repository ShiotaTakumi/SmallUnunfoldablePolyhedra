"""Enumerate all triangulations of the sphere (maximal planar graphs) by flipping edges.
Isomorphism is decided by a canonical code of the planar map (the least BFS code over all darts and both orientations)."""
import sys


def rotation(faces, n):
    """For each vertex, the cyclic sequence of its neighbours (following the orientation of the faces)."""
    nxt = {}
    for f in faces:
        for k in range(3):
            u, v, w = f[k], f[(k + 1) % 3], f[(k + 2) % 3]
            nxt[(u, w)] = v          # around u, v comes after w
    rot = []
    for u in range(n):
        nb = [w for (x, w) in nxt if x == u]
        start = nb[0]
        seq = [start]
        while True:
            w = nxt[(u, seq[-1])]
            if w == start:
                break
            seq.append(w)
        rot.append(seq)
    return rot


def code(rot, n, u0, v0, s):
    num = {u0: 0}
    order = [u0]
    ref = {u0: v0}
    out = []
    i = 0
    while i < len(order):
        u = order[i]
        i += 1
        r = rot[u]
        k = r.index(ref[u])
        seq = [r[(k + s * j) % len(r)] for j in range(len(r))]
        for w in seq:
            if w not in num:
                num[w] = len(order)
                order.append(w)
                ref[w] = u
        out.append(tuple(num[w] for w in seq))
    return tuple(out)


def canon(faces, n):
    rot = rotation(faces, n)
    best = None
    for u in range(n):
        for v in rot[u]:
            for s in (1, -1):
                c = code(rot, n, u, v, s)
                if best is None or c < best:
                    best = c
    return best


def flips(faces):
    out = []
    edge_face = {}
    for i, f in enumerate(faces):
        for k in range(3):
            edge_face[(f[k], f[(k + 1) % 3])] = i
    edges = {frozenset(e) for e in edge_face}
    for u, v in list(edge_face):
        if u > v:
            continue
        i, j = edge_face[(u, v)], edge_face[(v, u)]
        x = [w for w in faces[i] if w not in (u, v)][0]
        y = [w for w in faces[j] if w not in (u, v)][0]
        if frozenset((x, y)) in edges:
            continue
        deg_u = sum(1 for e in edges if u in e)
        deg_v = sum(1 for e in edges if v in e)
        if deg_u <= 3 or deg_v <= 3:
            continue
        nf = [f for t, f in enumerate(faces) if t not in (i, j)] + [(x, u, y), (y, v, x)]
        out.append(nf)
    return out


def start(n):
    """The bipyramid with n vertices (its base is an (n-2)-gon)."""
    m = n - 2
    faces = []
    for i in range(m):
        a, b = i, (i + 1) % m
        faces.append((a, b, m))        # the upper apex m
        faces.append((b, a, m + 1))    # the lower apex m+1
    return faces


def all_triangulations(n):
    f0 = start(n)
    seen = {canon(f0, n): f0}
    stack = [f0]
    while stack:
        f = stack.pop()
        for g in flips(f):
            c = canon(g, n)
            if c not in seen:
                seen[c] = g
                stack.append(g)
    return list(seen.values())


if __name__ == "__main__":
    for n in range(5, int(sys.argv[1]) + 1 if len(sys.argv) > 1 else 10):
        ts = all_triangulations(n)
        print(n, len(ts))
