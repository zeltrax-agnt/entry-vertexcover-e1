"""Exact minimum vertex cover sizes for a batch of graphs (N <= 40).

Per graph: split into connected components; a bipartite component is
solved by Koenig's theorem (maximum matching), any other component by
peeling degree<=1 vertices into a maximum independent set and running
a Tomita-style maximum-clique branch and bound (greedy colouring bound)
on the complement graph.  Cover size = component size - MIS size.
"""
import os


def greedy_clique(cadj, mask):
    """Size of a greedy clique in the complement graph (equivalently a
    greedy independent set of the original): repeatedly take a vertex
    of maximum complement degree in what remains."""
    c = 0
    while mask:
        bv = -1
        bd = -1
        m = mask
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            d = (cadj[v] & mask).bit_count()
            if d > bd:
                bd = d
                bv = v
        c += 1
        mask &= cadj[bv]
    return c


def mis_size(adj, comp):
    """Maximum independent set size of the induced subgraph on comp
    (adj is the full adjacency-mask list; comp is non-bipartite)."""
    # Peel vertices of degree <= 1: some maximum independent set
    # contains each such vertex, so take it and drop its closed
    # neighbourhood.
    taken = 0
    mask = comp
    while mask:
        leaf = -1
        m = mask
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            if (adj[v] & mask).bit_count() <= 1:
                leaf = v
                break
        if leaf < 0:
            break
        taken += 1
        mask &= ~(adj[leaf] | (1 << leaf))
    if not mask:
        return taken

    # Compact the survivors to 0..k-1.  When the graph is sparse,
    # order by increasing degree: in the complement graph (where the
    # clique search runs) that is decreasing degree, which makes the
    # greedy colouring bound much tighter.
    verts = []
    m = mask
    while m:
        b = m & -m
        verts.append(b.bit_length() - 1)
        m ^= b
    k = len(verts)
    degs = [(adj[v] & mask).bit_count() for v in verts]
    if sum(degs) < 0.7 * k * k and max(degs) - min(degs) > 2:
        order = sorted(range(k), key=degs.__getitem__)
        verts = [verts[i] for i in order]
    pos = {v: i for i, v in enumerate(verts)}
    cadj = [0] * k  # complement adjacency
    full = (1 << k) - 1
    for i, v in enumerate(verts):
        nb = adj[v] & mask
        cm = 0
        m = nb
        while m:
            b = m & -m
            cm |= 1 << pos[b.bit_length() - 1]
            m ^= b
        cadj[i] = full & ~cm & ~(1 << i)

    # Lower bound for the clique search: greedy clique of the
    # complement graph.
    best = [greedy_clique(cadj, full)]
    cadj_local = cadj

    def expand(r, p):
        # Greedy colouring of p in the complement graph; colours give
        # the bound r + colour <= best for pruning (Tomita MCS).
        lst = []
        colour = 0
        q = p
        while q:
            colour += 1
            avail = q
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                lst.append((v, colour))
                q ^= b
                avail &= ~b
                avail &= ~cadj_local[v]
        for i in range(len(lst) - 1, -1, -1):
            v, c = lst[i]
            if r + c <= best[0]:
                return
            new_p = p & cadj_local[v]
            if new_p:
                expand(r + 1, new_p)
            elif r + 1 > best[0]:
                best[0] = r + 1
            p &= ~(1 << v)

    expand(0, full)
    return taken + best[0]


def bipartite_cover(adj, comp):
    """Minimum vertex cover of comp if it is bipartite (Koenig:
    size of a maximum matching), else None."""
    colour_mask = [0, 0]
    seed = comp & -comp
    colour_mask[0] = seed
    stack = [seed.bit_length() - 1]
    colour = [-1] * len(adj)
    colour[stack[0]] = 0
    while stack:
        v = stack.pop()
        cv = colour[v]
        nb = adj[v] & comp
        if nb & colour_mask[cv]:
            return None
        new = nb & ~colour_mask[0] & ~colour_mask[1]
        colour_mask[1 - cv] |= new
        while new:
            b = new & -new
            u = b.bit_length() - 1
            colour[u] = 1 - cv
            stack.append(u)
            new ^= b
    # Maximum matching (Kuhn) from the smaller colour class.
    left_mask, right_mask = colour_mask
    if left_mask.bit_count() > right_mask.bit_count():
        left_mask, right_mask = right_mask, left_mask
    match_r = {}  # right vertex -> left vertex

    def try_khun(v, seen):
        nb = adj[v] & right_mask
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            nb ^= b
            if u in seen:
                continue
            seen.add(u)
            if u not in match_r or try_khun(match_r[u], seen):
                match_r[u] = v
                return True
        return False

    matching = 0
    m = left_mask
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        if try_khun(v, set()):
            matching += 1
    return matching


def cover_size(adj, n):
    """Minimum vertex cover size of one graph."""
    remaining = (1 << n) - 1
    total = 0
    while remaining:
        # Extract one connected component by frontier expansion.
        seed = remaining & -remaining
        comp = seed
        frontier = seed
        while frontier:
            nbrs = 0
            f = frontier
            while f:
                b = f & -f
                nbrs |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nbrs & remaining & ~comp
            comp |= frontier
        remaining &= ~comp
        if comp & (comp - 1) == 0:
            continue  # isolated vertex: never in a cover
        bc = bipartite_cover(adj, comp)
        if bc is not None:
            total += bc
        else:
            total += comp.bit_count() - mis_size(adj, comp)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = list(map(int, fh.read().split()))
    answers = []
    cache = {}
    i = 1
    for _ in range(data[0]):
        n = data[i]
        m = data[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u = data[i]
            v = data[i + 1]
            i += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        key = tuple(adj)
        ans = cache.get(key)
        if ans is None:
            ans = cover_size(adj, n)
            cache[key] = ans
        answers.append(str(ans))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
