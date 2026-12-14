"""Minimum vertex cover size for a batch of graphs (N <= 40).

Answer per graph is N - alpha, alpha the size of a maximum independent
set.  Components are solved apart: bipartite components exactly by
Koenig's theorem (alpha = n - maximum matching), the rest by a bitmask
maximum-clique branch and bound on the complement graph with a greedy
colouring bound (Tomita-style), seeded by greedy cliques.
"""

import os
import sys

sys.setrecursionlimit(10000)


def greedy_clique(adj, cand):
    """One greedy clique of the graph given by adjacency masks `adj`."""
    size = 0
    while cand:
        # take the candidate keeping the most candidates alive
        best_v = -1
        best_keep = -1
        m = cand
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            keep = (cand & adj[v]).bit_count()
            if keep > best_keep:
                best_keep = keep
                best_v = v
            m ^= lsb
        size += 1
        cand &= adj[best_v]
    return size


def colour_sort(adj, cand):
    """Greedy colouring of `cand`; vertices in non-decreasing colour order."""
    verts = []
    colours = []
    uncoloured = cand
    colour = 0
    while uncoloured:
        colour += 1
        avail = uncoloured
        while avail:
            lsb = avail & -avail
            v = lsb.bit_length() - 1
            verts.append(v)
            colours.append(colour)
            uncoloured ^= lsb
            avail &= ~adj[v]
            avail ^= lsb
    return verts, colours


def max_clique(adj, n):
    """Size of a maximum clique; adj[v] is v's neighbour mask (no self)."""
    full = (1 << n) - 1
    best = greedy_clique(adj, full)
    # a second greedy pass from the highest-degree vertex's neighbourhood
    top = max(range(n), key=lambda v: adj[v].bit_count())
    seeded = 1 + greedy_clique(adj, adj[top])
    if seeded > best:
        best = seeded
    if best == n:
        return best

    def expand(size, verts, colours, cand):
        nonlocal best
        for i in range(len(verts) - 1, -1, -1):
            if size + colours[i] <= best:
                return
            v = verts[i]
            new_cand = cand & adj[v]
            if new_cand:
                nv, nc = colour_sort(adj, new_cand)
                expand(size + 1, nv, nc, new_cand)
            elif size + 1 > best:
                best = size + 1
            cand &= ~(1 << v)

    verts, colours = colour_sort(adj, full)
    # when the root colouring already meets the incumbent, branching
    # can only confirm what the greedy passes found
    if colours[-1] > best:
        expand(0, verts, colours, full)
    return best


def bipartite_alpha(adj, verts, side):
    """Alpha of a bipartite component via maximum matching (Kuhn)."""
    left = [v for v in verts if side[v] == 0]
    match_r = {}

    def augment(u, seen):
        m = adj[u]
        while m:
            lsb = m & -m
            w = lsb.bit_length() - 1
            m ^= lsb
            if w in seen:
                continue
            seen.add(w)
            if w not in match_r or augment(match_r[w], seen):
                match_r[w] = u
                return True
        return False

    matching = 0
    for u in left:
        if augment(u, set()):
            matching += 1
    return len(verts) - matching


def component_alpha(adj, verts, side):
    """Alpha of one connected component; side is its 2-colouring or None."""
    n = len(verts)
    if n == 1:
        return 1
    if side is not None:
        return bipartite_alpha(adj, verts, side)
    # order by ascending degree in G = descending degree in complement,
    # so the colouring picks well-connected complement vertices first
    order = sorted(verts, key=lambda v: adj[v].bit_count())
    pos = {v: i for i, v in enumerate(order)}
    full = (1 << n) - 1
    comp_adj = [0] * n
    for i, v in enumerate(order):
        mask = 0
        m = adj[v]
        while m:
            lsb = m & -m
            mask |= 1 << pos[lsb.bit_length() - 1]
            m ^= lsb
        comp_adj[i] = full & ~mask & ~(1 << i)
    return max_clique(comp_adj, n)


def cover_size(adj, n):
    """Minimum vertex cover size of the graph with adjacency masks adj."""
    unseen = (1 << n) - 1
    alpha = 0
    while unseen:
        lsb = unseen & -unseen
        start = lsb.bit_length() - 1
        if adj[start] == 0:
            alpha += 1
            unseen ^= lsb
            continue
        # flood one component, 2-colouring it on the way
        verts = []
        side = {start: 0}
        stack = [start]
        bipartite = True
        comp_mask = 0
        while stack:
            v = stack.pop()
            if comp_mask >> v & 1:
                continue
            comp_mask |= 1 << v
            verts.append(v)
            m = adj[v]
            while m:
                bit = m & -m
                w = bit.bit_length() - 1
                m ^= bit
                if w not in side:
                    side[w] = side[v] ^ 1
                    stack.append(w)
                elif side[w] == side[v]:
                    bipartite = False
        unseen &= ~comp_mask
        alpha += component_alpha(adj, verts, side if bipartite else None)
    return n - alpha


def main():
    in_dir = os.environ.get("INPUT_DIR", "/input")
    out_dir = os.environ.get("OUTPUT_DIR", "/output")
    names = sorted(name for name in os.listdir(in_dir) if name.endswith(".in"))
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    p = 1
    for _ in range(nums[0]):
        n, m = nums[p], nums[p + 1]
        p += 2
        adj = [0] * n
        for _ in range(m):
            u, v = nums[p], nums[p + 1]
            p += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(cover_size(adj, n)))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
