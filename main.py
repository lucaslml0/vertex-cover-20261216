#!/usr/bin/env python3
"""Exact minimum vertex cover for batches of graphs with at most 40 vertices.

Method: minimum vertex cover size = N - alpha(G), where alpha is the size of
a maximum independent set.  alpha is computed per connected component with a
Tomita-style MCS branch-and-bound maximum-clique search on the complement
graph (bitmask candidate sets, greedy coloring bound), preceded by
isolated-vertex and leaf reductions and a greedy independent-set lower bound.
Sparse bipartite components are solved exactly by maximum matching
(Koenig's theorem).  Vertices of irregular components are relabelled in
ascending degree order, which makes the greedy coloring in the search much
stronger on sparse and medium graphs.
"""

import os
import sys


def alpha_mcs(adj_h, cand, best):
    """Maximum clique size in graph adj_h restricted to mask `cand`.

    `best` is a lower bound (size of a known clique).  MCS branch and bound:
    greedily color the candidate set; a vertex colored c can only extend the
    current clique to depth + c, which prunes the search.
    """
    def expand(depth, p):
        nonlocal best
        verts = []
        cols = []
        v_append = verts.append
        c_append = cols.append
        color = 0
        rest = p
        while rest:
            color += 1
            q = rest
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                v_append(v)
                c_append(color)
                rest &= ~lsb
                q &= ~(adj_h[v] | lsb)
        for idx in range(len(verts) - 1, -1, -1):
            if depth + cols[idx] <= best:
                return
            v = verts[idx]
            new_p = p & adj_h[v]
            if new_p:
                if depth + 1 + new_p.bit_count() > best:
                    expand(depth + 1, new_p)
            elif depth + 1 > best:
                best = depth + 1
            p &= ~(1 << v)

    if cand.bit_count() > best:
        expand(0, cand)
    return best


def greedy_alpha(adj, cand, order):
    """Size of a greedy independent set, visiting vertices in `order`."""
    p = cand
    cnt = 0
    for v in order:
        bit = 1 << v
        if p & bit:
            cnt += 1
            p &= ~(bit | adj[v])
            if not p:
                break
    return cnt


def bipartite_tau(adj, verts):
    """If the induced subgraph on `verts` is bipartite, return its minimum
    vertex cover size (maximum matching, Koenig); otherwise return None."""
    color = {}
    left = []
    for s in verts:
        if s in color:
            continue
        color[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            if color[v] == 0:
                left.append(v)
            nb = adj[v]
            while nb:
                lsb = nb & -nb
                u = lsb.bit_length() - 1
                nb &= ~lsb
                c = color.get(u)
                if c is None:
                    color[u] = color[v] ^ 1
                    stack.append(u)
                elif c == color[v]:
                    return None
    # Kuhn's algorithm from the left side.
    match_r = {}

    def try_augment(v, seen):
        nb = adj[v]
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            nb &= ~lsb
            if u in seen:
                continue
            seen.add(u)
            if u not in match_r or try_augment(match_r[u], seen):
                match_r[u] = v
                return True
        return False

    tau = 0
    for v in left:
        if try_augment(v, set()):
            tau += 1
    return tau


def component_tau(adj, verts):
    """Minimum vertex cover size of one connected component.

    `adj` is the whole graph's adjacency bitmasks; `verts` the component's
    vertices (all of degree >= 1).
    """
    k = len(verts)
    if k == 1:
        return 0
    edges2 = 0
    degs = []
    for v in verts:
        d = adj[v].bit_count()
        degs.append(d)
        edges2 += d
    # Sparse components: a bipartite one is settled by matching, which also
    # covers trees and forests outright.
    if edges2 <= 8 * k:
        tau = bipartite_tau(adj, verts)
        if tau is not None:
            return tau
    # Relabel: ascending degree order for irregular components (regular ones
    # gain nothing and skip the cost; denser ones too -- relabelling costs
    # O(E) bit operations while their search tree is already small, so it
    # only pays when the average degree is at most 8).
    # sub[i] = adjacency of verts[order[i]] expressed in the new labels.
    if max(degs) - min(degs) > 1 and edges2 <= 8 * k:
        order = sorted(range(k), key=degs.__getitem__)
        pos = [0] * len(adj)
        for i, j in enumerate(order):
            pos[verts[j]] = i
        sub = [0] * k
        for i, j in enumerate(order):
            a = adj[verts[j]]
            na = 0
            while a:
                lsb = a & -a
                a &= ~lsb
                na |= 1 << pos[lsb.bit_length() - 1]
            sub[i] = na
    elif verts == list(range(k)):
        sub = adj
    else:
        pos = [0] * (max(verts) + 1)
        for i, v in enumerate(verts):
            pos[v] = i
        sub = [0] * k
        for i, v in enumerate(verts):
            a = adj[v]
            na = 0
            while a:
                lsb = a & -a
                a &= ~lsb
                na |= 1 << pos[lsb.bit_length() - 1]
            sub[i] = na

    # Reductions on the candidate mask: isolated vertices belong to some
    # maximum independent set; for a leaf, some maximum independent set
    # contains the leaf, so take it and delete leaf + its neighbour.
    cand = (1 << k) - 1
    alpha = 0
    while cand:
        leaf = -1
        leaf_nb = 0
        iso = 0
        p = cand
        while p:
            lsb = p & -p
            v = lsb.bit_length() - 1
            p &= ~lsb
            d = (sub[v] & cand).bit_count()
            if d == 0:
                iso |= lsb
            elif d == 1 and leaf < 0:
                leaf = v
                leaf_nb = sub[v] & cand
        if iso:
            alpha += iso.bit_count()
            cand &= ~iso
        elif leaf >= 0:
            alpha += 1
            cand &= ~((1 << leaf) | leaf_nb)
        else:
            break
    if not cand:
        return k - alpha

    # Greedy lower bounds for alpha on the remaining graph.  After the
    # ascending-degree relabel, index order is already min-degree-first.
    idx = [v for v in range(k) if cand >> v & 1]
    best = greedy_alpha(sub, cand, idx)
    rev = greedy_alpha(sub, cand, idx[::-1])
    if rev > best:
        best = rev

    full = (1 << k) - 1
    adj_h = [full & ~sub[v] & ~(1 << v) for v in range(k)]
    alpha += alpha_mcs(adj_h, cand, best)
    return k - alpha


def solve_graph(n, adj, cache):
    key = (n, tuple(adj))
    hit = cache.get(key)
    if hit is not None:
        return hit
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    tau = 0
    rest = active
    while rest:
        lsb = rest & -rest
        comp = lsb
        frontier = lsb
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                f &= ~b
                nxt |= adj[b.bit_length() - 1]
            frontier = nxt & rest & ~comp
            comp |= frontier
        rest &= ~comp
        verts = []
        c = comp
        while c:
            b = c & -c
            verts.append(b.bit_length() - 1)
            c &= ~b
        tau += component_tau(adj, verts)
    cache[key] = tau
    return tau


_BIT = [1 << i for i in range(40)]


def solve(data):
    ints = list(map(int, data.split()))
    if not ints:
        return b""
    t = ints[0]
    i = 1
    out = []
    cache = {}
    bit = _BIT
    for _ in range(t):
        n = ints[i]
        m = ints[i + 1]
        i += 2
        adj = [0] * n
        if m:
            us = ints[i:i + 2 * m:2]
            vs = ints[i + 1:i + 2 * m:2]
            i += 2 * m
            for u, v in zip(us, vs):
                adj[u] |= bit[v]
                adj[v] |= bit[u]
        out.append(str(solve_graph(n, adj, cache)))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        entries = sorted(os.listdir(in_dir))
    except OSError:
        entries = []
    for entry in entries:
        if os.path.isfile(os.path.join(in_dir, entry)):
            name = entry
            break
    if name is None:
        # Local sample-check fallback only; grading always provides a file.
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.buffer.write(solve(data))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    result = solve(data)
    stem = name.rsplit(".", 1)[0] if "." in name else name
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, stem + ".out"), "wb") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()
