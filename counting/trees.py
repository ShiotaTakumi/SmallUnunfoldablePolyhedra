"""Spanning trees of the graph of a polyhedron, for checking the ZDD.

The cut edges of an edge unfolding form a spanning tree T of the graph of the polyhedron, and the
uncut edges correspond to a spanning tree of the dual graph. A path partial unfolding appears in the
edge unfolding if and only if none of its hinges is cut. So the edge unfolding for T has no MOPU,
and hence no overlap, if and only if T contains at least one hinge of every MOPU.
"""
from fractions import Fraction


def kirchhoff(n, edges):
    """The number of spanning trees (matrix-tree theorem, exact rational arithmetic)."""
    L = [[Fraction(0)] * n for _ in range(n)]
    for u, v in edges:
        L[u][u] += 1
        L[v][v] += 1
        L[u][v] -= 1
        L[v][u] -= 1
    M = [row[1:] for row in L[1:]]
    m = n - 1
    det = Fraction(1)
    for c in range(m):
        p = next((r for r in range(c, m) if M[r][c] != 0), None)
        if p is None:
            return 0
        if p != c:
            M[c], M[p] = M[p], M[c]
            det = -det
        det *= M[c][c]
        for r in range(c + 1, m):
            f = M[r][c] / M[c][c]
            if f:
                for t in range(c, m):
                    M[r][t] -= f * M[c][t]
    return int(det)


def spanning_trees(n, edges):
    """Yield the spanning trees, each as a bit set of edge numbers."""
    ne = len(edges)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    def connected_with(chosen_mask, start):
        # whether the chosen edges together with the edges from start on connect the graph
        adj = [[] for _ in range(n)]
        for e in range(ne):
            if (chosen_mask >> e) & 1 or e >= start:
                u, v = edges[e]
                adj[u].append(v)
                adj[v].append(u)
        seen = {0}
        st = [0]
        while st:
            x = st.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    st.append(y)
        return len(seen) == n

    def rec(e, mask, count):
        if count == n - 1:
            yield mask
            return
        if e == ne:
            return
        u, v = edges[e]
        ru, rv = find(u), find(v)
        if ru != rv:
            parent[ru] = rv
            yield from rec(e + 1, mask | (1 << e), count + 1)
            parent[ru] = ru
        if connected_with(mask, e + 1):
            yield from rec(e + 1, mask, count)

    yield from rec(0, 0, 0)


def count_without_overlap(n, edges, hinge_sets):
    """(the number of spanning trees, the number of them that contain a hinge of every MOPU)."""
    masks = [sum(1 << e for e in s) for s in hinge_sets]
    total = good = 0
    for T in spanning_trees(n, edges):
        total += 1
        if all(m & T for m in masks):
            good += 1
    return total, good
