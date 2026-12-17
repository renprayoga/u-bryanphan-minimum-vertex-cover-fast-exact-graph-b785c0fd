"""Minimum vertex cover, exact, for batches of up to 64 graphs (N <= 40).

MVC = N - (maximum independent set).  Per graph, in order:
  * bipartite graphs are solved exactly by Koenig's theorem
    (size of a maximum matching, Kuhn augmenting paths);
  * sparse graphs with leaves are kernelised first: degree <= 1
    vertices are stripped (a leaf belongs to some maximum independent
    set), the remaining components are solved apart, small ones by a
    bounded search tree (branch include/exclude on a maximum-degree
    vertex, taking degree <= 1 vertices for free);
  * everything else uses BBMC: a bitmask branch-and-bound maximum-
    clique search on the complement graph, bounded by a greedy
    colouring (colour classes are bitmasks), seeded by a greedy
    minimum-degree independent set.
Adjacency is stored as Python-int bitmasks throughout.
"""
import os
import sys

BITS = [1 << i for i in range(40)]


def greedy_mis(adj, P):
    """Greedy independent set: repeatedly take a minimum-degree vertex."""
    c = 0
    while P:
        bestv = -1
        bestd = 99
        p = P
        while p:
            lsb = p & -p
            v = lsb.bit_length() - 1
            p ^= lsb
            d = (adj[v] & P).bit_count()
            if d < bestd:
                bestd = d
                bestv = v
                if d == 0:
                    break
        c += 1
        P &= ~(adj[bestv] | (1 << bestv))
    return c


def bipartite_matching(adj, full):
    """Maximum matching size if bipartite, else None (Koenig)."""
    color0 = 0
    color1 = 0
    unseen = full
    left = []
    while unseen:
        seed = unseen & -unseen
        color0 |= seed
        unseen ^= seed
        frontier = seed
        side = 0
        while frontier:
            nb = 0
            f = frontier
            while f:
                lsb = f & -f
                nb |= adj[lsb.bit_length() - 1]
                f ^= lsb
            if side == 0:
                if nb & color0:
                    return None
                frontier = nb & unseen
                color1 |= frontier
            else:
                if nb & color1:
                    return None
                frontier = nb & unseen
                color0 |= frontier
            unseen &= ~frontier
            side ^= 1
    m = color0
    while m:
        lsb = m & -m
        left.append(lsb.bit_length() - 1)
        m ^= lsb
    left.sort(key=lambda v: adj[v].bit_count())
    match_r = [-1] * len(adj)
    seen = [0] * len(adj)
    stamp = [0]

    def augment(u):
        nb = adj[u]
        while nb:
            lsb = nb & -nb
            v = lsb.bit_length() - 1
            nb ^= lsb
            if seen[v] == stamp[0]:
                continue
            seen[v] = stamp[0]
            w = match_r[v]
            if w < 0 or augment(w):
                match_r[v] = u
                return True
        return False

    total = 0
    for u in left:
        if adj[u]:
            stamp[0] += 1
            if augment(u):
                total += 1
    return total


def mis_branch(adj, P):
    """Exact maximum independent set size inside mask P (sparse graphs)."""
    best = [greedy_mis(adj, P)]

    def rec(P, cur):
        while True:
            if not P:
                if cur > best[0]:
                    best[0] = cur
                return
            if cur + P.bit_count() <= best[0]:
                return
            p = P
            maxv = -1
            maxd = -1
            low = -1
            while p:
                lsb = p & -p
                v = lsb.bit_length() - 1
                p ^= lsb
                d = (adj[v] & P).bit_count()
                if d <= 1:
                    low = v
                    break
                if d > maxd:
                    maxd = d
                    maxv = v
            if low >= 0:
                cur += 1
                P &= ~(adj[low] | (1 << low))
                continue
            break
        v = maxv
        bit = 1 << v
        rec(P & ~bit, cur)
        rec(P & ~(adj[v] | bit), cur + 1)

    rec(P, 0)
    return best[0]


def mis_bbmc(adj, P):
    """Exact MIS size inside P via max-clique BBMC on the complement."""
    comp = [0] * len(adj)
    m = P
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        comp[v] = P & ~adj[v] & ~lsb
    best = [greedy_mis(adj, P)]

    def color_sort(Q):
        classes = []
        while Q:
            rest = Q
            cm = 0
            while rest:
                lsb = rest & -rest
                v = lsb.bit_length() - 1
                cm |= lsb
                Q ^= lsb
                rest &= ~lsb
                rest &= ~comp[v]
            classes.append(cm)
        return classes

    def expand(depth, cand, classes):
        while classes:
            if depth + len(classes) <= best[0]:
                return
            cm = classes[-1]
            lsb = cm & -cm
            v = lsb.bit_length() - 1
            cm ^= lsb
            if cm:
                classes[-1] = cm
            else:
                classes.pop()
            cand ^= lsb
            new = cand & comp[v]
            if new:
                expand(depth + 1, new, color_sort(new))
            elif depth + 1 > best[0]:
                best[0] = depth + 1

    expand(0, P, color_sort(P))
    return best[0]


def solve_graph(n, adj):
    full = (1 << n) - 1
    active = 0
    edges2 = 0
    leaves = 0
    for v in range(n):
        d = adj[v].bit_count()
        edges2 += d
        if d:
            active |= 1 << v
            if d == 1:
                leaves += 1
    if not active:
        return 0
    matching = bipartite_matching(adj, full)
    if matching is not None:
        return matching
    # Dense, or no leaves to strip: BBMC on the whole active graph.
    if edges2 >= 18 * n or not leaves:
        return active.bit_count() - mis_bbmc(adj, active)
    # Sparse with leaves: strip degree <= 1 vertices (a leaf is always
    # in some maximum independent set, together with removing its
    # neighbour), then solve each remaining component apart.
    alive = active
    deg = [adj[v].bit_count() for v in range(n)]
    queue = [v for v in range(n) if (alive >> v) & 1 and deg[v] <= 1]
    taken = 0
    while queue:
        v = queue.pop()
        bit = 1 << v
        if not alive & bit:
            continue
        if deg[v] == 0:
            taken += 1
            alive ^= bit
            continue
        if deg[v] > 1:
            continue
        u = (adj[v] & alive).bit_length() - 1
        taken += 1
        alive &= ~(bit | (1 << u))
        upd = (adj[u] | adj[v]) & alive
        while upd:
            lsb = upd & -upd
            w = lsb.bit_length() - 1
            upd ^= lsb
            deg[w] = (adj[w] & alive).bit_count()
            if deg[w] <= 1:
                queue.append(w)
    mis = taken
    rem = alive
    while rem:
        seed = rem & -rem
        comp = seed
        frontier = seed
        while frontier:
            nb = 0
            f = frontier
            while f:
                lsb = f & -f
                nb |= adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = nb & rem & ~comp
            comp |= frontier
        rem &= ~comp
        # Stripping can leave a bipartite core even if the whole
        # graph was not bipartite.
        mm = bipartite_matching(adj, comp) if taken else None
        if mm is not None:
            mis += comp.bit_count() - mm
        elif comp.bit_count() <= 24:
            mis += mis_branch(adj, comp)
        else:
            mis += mis_bbmc(adj, comp)
    return active.bit_count() - mis


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    idx = 1
    out = []
    for _ in range(t):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        bits = BITS
        for _ in range(m):
            u = nums[idx]
            v = nums[idx + 1]
            idx += 2
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        out.append(str(solve_graph(n, adj)))
    return ("\n".join(out) + "\n").encode()


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve(data)
        stem = name[:-3] if name.endswith(".in") else name
        with open("/output/" + stem + ".out", "wb") as fh:
            fh.write(result)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
