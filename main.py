"""Exact minimum vertex cover size for a batch of small graphs.

The cover size is n - alpha, where alpha is the size of a maximum
independent set (MIS).  Each graph is reduced before the exact search:

* isolated vertices never belong to a cover, so they are dropped;
* a vertex of degree at most one can always be placed in some maximum
  independent set together with the removal of its only neighbour
  (the classic leaf reduction), and a vertex of degree two is folded
  into its neighbours (or taken outright when they are adjacent),
  each step preserving alpha up to a counted offset;
* the remaining core is split into connected components, which are
  independent subproblems.

Each core component is then solved exactly as a maximum clique problem
on the complement graph, with a greedy colouring of the candidate set
supplying the branch-and-bound upper bound (a colour class of the
complement is a clique of the original graph, so an independent set
meets it at most once).  A greedy independent set seeds the lower
bound, and a maximal matching gives a second upper bound
(alpha <= n - matching size) that settles many structured graphs
without any search at all.

Input is the single file in MAKEFUN_INPUT_DIR (default /input);
answers go to the matching .out file in MAKEFUN_OUTPUT_DIR
(default /output), one integer per line.
"""

import os


def reduce_graph(adj, alive):
    """Shrink the graph by leaf and degree-two reductions.

    Returns (taken, remaining mask) with alpha(original) equal to
    taken + alpha(remaining).  `adj` is mutated by folding: a folded
    vertex reuses one neighbour's label, so adjacency rows of removed
    vertices may be stale and are always masked by the alive set.
    """
    taken = 0
    while alive:
        deg = [0] * 40
        queue = []
        rest = alive
        while rest:
            bit = rest & -rest
            v = bit.bit_length() - 1
            rest ^= bit
            d = (adj[v] & alive).bit_count()
            deg[v] = d
            if d <= 1:
                queue.append(v)
        head = 0
        while head < len(queue):
            v = queue[head]
            head += 1
            bit_v = 1 << v
            if not alive & bit_v:
                continue
            nbrs = adj[v] & alive
            taken += 1
            alive &= ~bit_v
            if nbrs:
                # v is a leaf: its neighbour u is excluded, and every
                # other neighbour of u loses one incident edge.
                u = nbrs.bit_length() - 1
                alive &= ~(1 << u)
                around = adj[u] & alive
                while around:
                    bit = around & -around
                    w = bit.bit_length() - 1
                    around ^= bit
                    deg[w] -= 1
                    if deg[w] <= 1:
                        queue.append(w)
        # No vertex of degree <= 1 remains; look for one of degree 2.
        folded = False
        rest = alive
        while rest:
            bit = rest & -rest
            v = bit.bit_length() - 1
            rest ^= bit
            if deg[v] != 2:
                continue
            nbrs = adj[v] & alive
            low = nbrs & -nbrs
            a = low.bit_length() - 1
            b = (nbrs ^ low).bit_length() - 1
            taken += 1
            folded = True
            if adj[a] >> b & 1:
                # v sits in a triangle: some maximum independent set
                # contains v, so take it and drop the whole triangle.
                alive &= ~((1 << v) | (1 << a) | (1 << b))
            else:
                # Fold v, a, b into a single vertex (reusing a's
                # label) joined to every neighbour of a or b.
                around = (adj[a] | adj[b]) & alive
                around &= ~((1 << v) | (1 << a) | (1 << b))
                via_b = adj[b] & alive & ~((1 << v) | (1 << a) | (1 << b))
                while via_b:
                    w_bit = via_b & -via_b
                    via_b ^= w_bit
                    w = w_bit.bit_length() - 1
                    adj[w] = (adj[w] & ~(1 << b)) | (1 << a)
                adj[a] = around
                alive &= ~((1 << v) | (1 << b))
            break
        if not folded:
            break
    return taken, alive


def greedy_independent(adj, mask, order):
    """Size of the independent set obtained by scanning `order`."""
    blocked = 0
    size = 0
    for v in order:
        bit = 1 << v
        if mask & bit and not blocked & bit:
            size += 1
            blocked |= adj[v] | bit
    return size


def matching_bound(adj, mask):
    """Upper bound on alpha from a greedy maximal matching."""
    unmatched = mask
    pairs = 0
    while unmatched:
        bit = unmatched & -unmatched
        v = bit.bit_length() - 1
        unmatched ^= bit
        partners = adj[v] & unmatched
        if partners:
            unmatched &= ~(partners & -partners)
            pairs += 1
    return mask.bit_count() - pairs


def max_clique_complement(adj, mask, lower):
    """Exact alpha of the graph (adj, mask) via clique search on the
    complement, seeded with a known feasible `lower` bound.

    Candidates are greedily coloured in the complement graph; the
    colour of a vertex bounds how many more clique vertices can still
    be added from the prefix ending at that vertex, which prunes the
    branch-and-bound.  Colouring picks the lowest-numbered candidate
    first, so the caller relabels sparse components to make that a
    good order (see component_alpha).
    """
    hadj = [0] * 40
    rest = mask
    while rest:
        bit = rest & -rest
        v = bit.bit_length() - 1
        rest ^= bit
        hadj[v] = mask & ~adj[v] & ~bit

    best = lower

    def colour_sort(cand):
        pairs = []
        append = pairs.append
        remaining = cand
        colour = 0
        while remaining:
            colour += 1
            avail = remaining
            while avail:
                bit = avail & -avail
                v = bit.bit_length() - 1
                append((colour, v))
                remaining ^= bit
                avail = (avail & ~hadj[v]) ^ bit
        return pairs

    def expand(depth, pairs, cand_mask):
        nonlocal best
        for colour, v in reversed(pairs):
            if depth + colour <= best:
                return
            new_mask = cand_mask & hadj[v]
            if new_mask:
                sub = colour_sort(new_mask)
                if depth + 1 + sub[-1][0] > best:
                    expand(depth + 1, sub, new_mask)
            elif depth + 1 > best:
                best = depth + 1
            cand_mask &= ~(1 << v)

    pairs = colour_sort(mask)
    if pairs[-1][0] > best:
        expand(0, pairs, mask)
    return best


def relabel(adj, mask, vertices, order):
    """Rebuild the component with vertices numbered by `order`."""
    new_index = [0] * 40
    for i, v in enumerate(order):
        new_index[v] = i
    new_adj = [0] * len(order)
    for v in vertices:
        nbrs = adj[v] & mask
        out = 0
        while nbrs:
            bit = nbrs & -nbrs
            out |= 1 << new_index[bit.bit_length() - 1]
            nbrs ^= bit
        new_adj[new_index[v]] = out
    return new_adj, (1 << len(order)) - 1


def component_alpha(adj, mask):
    """Exact MIS size of one leaf-free connected component."""
    vertices = []
    rest = mask
    while rest:
        bit = rest & -rest
        vertices.append(bit.bit_length() - 1)
        rest ^= bit
    degree = {v: (adj[v] & mask).bit_count() for v in vertices}
    n = len(vertices)
    if max(degree.values()) <= 2:
        # A leaf-free component of maximum degree two is a cycle.
        return n // 2
    avg_degree = sum(degree.values()) / n
    order = sorted(vertices, key=degree.get)
    if n >= 24 and avg_degree <= 12:
        # Sparse and large enough for the search to matter: number the
        # vertices by rising degree, breaking ties towards vertices in
        # many triangles, so the colouring above seeds each colour
        # class with a vertex of a large clique of the original graph.
        triangles = [0] * 40
        for v in vertices:
            higher = mask & ~((1 << (v + 1)) - 1)
            nbrs = adj[v] & higher
            while nbrs:
                bit = nbrs & -nbrs
                u = bit.bit_length() - 1
                nbrs ^= bit
                common = adj[v] & adj[u] & higher & ~((1 << (u + 1)) - 1)
                while common:
                    w_bit = common & -common
                    common ^= w_bit
                    triangles[v] += 1
                    triangles[u] += 1
                    triangles[w_bit.bit_length() - 1] += 1
        order.sort(key=lambda v: (degree[v], -triangles[v]))
        adj, mask = relabel(adj, mask, vertices, order)
        order = range(n)
    elif n >= 24 and avg_degree <= 20 and degree[order[-1]] - degree[order[0]] >= 4:
        # Degrees vary enough that numbering by degree alone pays.
        adj, mask = relabel(adj, mask, vertices, order)
        order = range(n)
    # Greedy lower bound, cheapest (lowest degree) vertices first.
    lower = greedy_independent(adj, mask, order)
    if lower == matching_bound(adj, mask):
        return lower
    return max_clique_complement(adj, mask, lower)


def cover_size(n, adj):
    alive = 0
    for v in range(n):
        if adj[v]:
            alive |= 1 << v
    if not alive:
        return 0
    active = alive.bit_count()
    taken, core = reduce_graph(adj, alive)
    alpha = taken
    while core:
        # Flood-fill one connected component of the core.
        seed = core & -core
        comp = seed
        frontier = seed
        while frontier:
            reached = 0
            rest = frontier
            while rest:
                bit = rest & -rest
                reached |= adj[bit.bit_length() - 1]
                rest ^= bit
            frontier = reached & core & ~comp
            comp |= frontier
        core &= ~comp
        if comp & (comp - 1) == 0:
            alpha += 1
        else:
            alpha += component_alpha(adj, comp)
    return active - alpha


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    pos = 1
    for _ in range(nums[0]):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(cover_size(n, adj)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
