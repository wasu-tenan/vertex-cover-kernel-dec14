# Minimum vertex cover via maximum independent set (answer = N - alpha).
#
# Method, per graph:
#   * adjacency as Python int bitmasks (at most 40 vertices);
#   * split into connected components (alpha adds over components);
#   * repeatedly take a vertex of degree <= 1 into the independent set
#     (some maximum independent set contains it) and delete it together
#     with its neighbour -- this alone solves forests;
#   * solve each remaining core exactly as a maximum clique problem on
#     the complement graph with a Tomita-style branch and bound: a greedy
#     colouring of the complement (equivalently a partition of the core
#     into cliques of the original graph) gives the upper bound, and
#     vertices are branched on in reverse colour order.
#   * when degrees vary a lot, vertices are first relabelled in
#     increasing degree order, which makes the greedy colouring much
#     tighter on irregular graphs; on very sparse cores the degree <= 1
#     reduction is also applied inside the search.
#   * near-regular cores of average degree at most 3.5 instead go to a
#     branch-and-reduce search (below) whose degree-2 folding
#     reduction is strong exactly where the colouring bound is weak;
#   * a bipartite core (grids, even cycles, complete bipartite and
#     regular bipartite graphs all survive the leaf reduction) is
#     solved in polynomial time instead of by search: by Koenig's
#     theorem its minimum vertex cover equals a maximum matching, so
#     alpha = core size - matching size.  Two-colouring the core by
#     bitmask frontier expansion either proves it bipartite or finds
#     an odd cycle early, so non-bipartite cores pay almost nothing
#     for the test before falling through to the searches below.
# A greedy independent set (both vertex orders) seeds the lower bound.
import os

BIT = [1 << i for i in range(40)]


def alpha_core(adj, mask, sparse):
    """Exact independence number of the subgraph induced by mask."""
    # Greedy lower bound, forward and reverse vertex order.
    verts = []
    m = mask
    while m:
        lsb = m & -m
        verts.append(lsb.bit_length() - 1)
        m ^= lsb
    best = 0
    for order in (verts, verts[::-1]):
        rest = mask
        count = 0
        for v in order:
            if rest & BIT[v]:
                count += 1
                rest &= ~(adj[v] | BIT[v])
        if count > best:
            best = count

    def expand(mask, depth):
        nonlocal best
        if sparse:
            # Take degree <= 1 vertices into the set for free.
            while True:
                leaf = -1
                m = mask
                while m:
                    lsb = m & -m
                    v = lsb.bit_length() - 1
                    m ^= lsb
                    if (adj[v] & mask).bit_count() <= 1:
                        leaf = v
                        break
                if leaf < 0:
                    break
                depth += 1
                mask &= ~(adj[leaf] | BIT[leaf])
            if not mask:
                if depth > best:
                    best = depth
                return
        # Greedy colouring of the complement: partition mask into
        # cliques of the original graph, colours 1, 2, ... in order.
        order = []
        colours = []
        colour = 0
        rem = mask
        while rem:
            colour += 1
            cand = rem
            while cand:
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                order.append(v)
                colours.append(colour)
                rem ^= lsb
                cand &= adj[v]
        rest = mask
        for i in range(len(order) - 1, -1, -1):
            if depth + colours[i] <= best:
                return
            v = order[i]
            rest &= ~BIT[v]
            # Candidates that can still join v: non-neighbours in the
            # original graph among the vertices not yet branched on.
            new = rest & ~adj[v]
            if new:
                expand(new, depth + 1)
            elif depth + 1 > best:
                best = depth + 1

    expand(mask, 0)
    return best


def alpha_sparse(adj, mask):
    """Exact independence number of a sparse core, by branch and reduce.

    Reductions: a vertex of degree at most 1 is taken into the set; a
    degree-2 vertex whose neighbours are adjacent forms a triangle, of
    which exactly one vertex can be taken and the rest of the graph is
    then free of all three; a degree-2 vertex whose neighbours are not
    adjacent is folded -- the three vertices are replaced by one vertex
    joined to all their other neighbours, and the independence number
    drops by exactly one.  Otherwise branch on a vertex of maximum
    degree (exclude it, then include it), pruning with the same
    clique-cover bound as the colouring above.
    """
    verts = []
    m = mask
    while m:
        lsb = m & -m
        verts.append(lsb.bit_length() - 1)
        m ^= lsb
    best = 0
    for order in (verts, verts[::-1]):
        rest = mask
        count = 0
        for v in order:
            if rest & BIT[v]:
                count += 1
                rest &= ~(adj[v] | BIT[v])
        if count > best:
            best = count

    def rec(adj, mask, cur):
        nonlocal best
        while True:
            if not mask:
                if cur > best:
                    best = cur
                return
            if cur + mask.bit_count() <= best:
                return
            # Clique-cover bound: partition into cliques of the graph.
            limit = best - cur
            colours = 0
            rem = mask
            over = False
            while rem:
                colours += 1
                if colours > limit:
                    over = True
                    break
                cand = rem
                while cand:
                    lsb = cand & -cand
                    v = lsb.bit_length() - 1
                    rem ^= lsb
                    cand &= adj[v]
            if not over:
                return
            branch = -1
            branch_deg = -1
            special = -1
            special_deg = -1
            m = mask
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                d = (adj[v] & mask).bit_count()
                if d <= 1:
                    special = v
                    special_deg = d
                    break
                if d == 2 and special < 0:
                    special = v
                    special_deg = 2
                if d > branch_deg:
                    branch_deg = d
                    branch = v
            if special >= 0 and special_deg <= 1:
                cur += 1
                mask &= ~(adj[special] | BIT[special])
                continue
            if special >= 0:
                v = special
                nb = adj[v] & mask
                a = (nb & -nb).bit_length() - 1
                b = (nb & ~BIT[a]).bit_length() - 1
                if (adj[a] >> b) & 1:
                    cur += 1
                    mask &= ~(BIT[v] | BIT[a] | BIT[b])
                    continue
                # Fold v, a, b into a single vertex reusing v's index.
                new_nb = ((adj[a] | adj[b]) & mask) & ~(BIT[v] | BIT[a] | BIT[b])
                adj = adj[:]
                m = mask
                while m:
                    lsb = m & -m
                    u = lsb.bit_length() - 1
                    m ^= lsb
                    adj[u] &= ~(BIT[a] | BIT[b])
                adj[v] = new_nb
                m = new_nb
                while m:
                    lsb = m & -m
                    u = lsb.bit_length() - 1
                    m ^= lsb
                    adj[u] |= BIT[v]
                cur += 1
                mask &= ~(BIT[a] | BIT[b])
                continue
            break
        rec(adj, mask & ~BIT[branch], cur)
        rec(adj, mask & ~(adj[branch] | BIT[branch]), cur + 1)

    rec(adj[:], mask, 0)
    return best


def alpha_bipartite(adj, mask):
    """Independence number of mask if it is bipartite, else None.

    Two-colours the induced subgraph by bitmask frontier expansion
    (the leaf reduction can disconnect a component, so uncoloured
    seeds are taken until none remain).  A neighbour found on the
    same side proves an odd cycle and returns None.  Otherwise a
    maximum matching is built from the smaller side in increasing
    degree order: a greedy pass first pairs every vertex that has a
    free neighbour (without it, uniform neighbourhoods such as
    complete bipartite graphs make augmenting paths chain through
    almost every earlier vertex), then Kuhn's augmenting-path
    search repairs the few vertices left unmatched.  Koenig's
    theorem then gives alpha = |mask| - matching size.
    """
    left = 0
    right = 0
    uncoloured = mask
    while uncoloured:
        seed = uncoloured & -uncoloured
        left |= seed
        uncoloured ^= seed
        frontier = seed
        frontier_is_left = True
        while frontier:
            neighbours = 0
            f = frontier
            while f:
                bit = f & -f
                neighbours |= adj[bit.bit_length() - 1]
                f ^= bit
            neighbours &= mask
            if neighbours & (left if frontier_is_left else right):
                return None
            new = neighbours & uncoloured
            if frontier_is_left:
                right |= new
            else:
                left |= new
            uncoloured &= ~new
            frontier = new
            frontier_is_left = not frontier_is_left

    if left.bit_count() > right.bit_count():
        left, right = right, left
    starts = []
    m = left
    while m:
        bit = m & -m
        v = bit.bit_length() - 1
        starts.append(((adj[v] & right).bit_count(), v))
        m ^= bit
    starts.sort()

    match_right = [-1] * 40
    seen = [0] * 40
    token = 0

    def augment(u):
        cand = adj[u] & right
        while cand:
            bit = cand & -cand
            v = bit.bit_length() - 1
            cand ^= bit
            if seen[v] == token:
                continue
            seen[v] = token
            if match_right[v] < 0 or augment(match_right[v]):
                match_right[v] = u
                return True
        return False

    # Greedy pre-matching, then augment only the leftovers.
    matched = 0
    taken = 0
    unmatched = []
    for _, u in starts:
        free = adj[u] & right & ~taken
        if free:
            bit = free & -free
            match_right[bit.bit_length() - 1] = u
            taken |= bit
            matched += 1
        else:
            unmatched.append(u)
    limit = right.bit_count()
    for u in unmatched:
        if matched == limit:
            break
        token += 1
        if augment(u):
            matched += 1
    return mask.bit_count() - matched


def alpha_graph(adj, n):
    """Exact independence number of one graph given by bitmask rows."""
    total = 0
    remaining = (1 << n) - 1
    while remaining:
        # One connected component, by bitmask frontier expansion.
        lsb = remaining & -remaining
        comp = lsb
        frontier = lsb
        while frontier:
            neighbours = 0
            f = frontier
            while f:
                bit = f & -f
                neighbours |= adj[bit.bit_length() - 1]
                f ^= bit
            frontier = neighbours & remaining & ~comp
            comp |= frontier
        remaining &= ~comp

        # Degree <= 1 reduction; the last scan also yields the core
        # vertices and their degrees.
        mask = comp
        while mask:
            leaf = -1
            verts = []
            degs = []
            m = mask
            while m:
                bit = m & -m
                v = bit.bit_length() - 1
                m ^= bit
                d = (adj[v] & mask).bit_count()
                verts.append(v)
                degs.append(d)
                if d <= 1:
                    leaf = v
                    break
            if leaf < 0:
                break
            total += 1
            mask &= ~(adj[leaf] | BIT[leaf])
        if not mask:
            continue

        # Bipartite cores need no search at all (Koenig, above).
        # This also covers sparse bipartite cores where folding is
        # weak, such as cubic bipartite graphs; on grids and even
        # cycles, where folding is already fast, the matching costs
        # about the same.
        bip = alpha_bipartite(adj, mask)
        if bip is not None:
            total += bip
            continue

        size = len(verts)
        avg_deg = sum(degs) / size
        spread = max(degs) - min(degs)
        if avg_deg <= 3.5 and spread <= 2:
            total += alpha_sparse(adj, mask)
        elif spread >= 4 and avg_deg <= 13:
            # Relabel the core in increasing degree order.
            order = [v for _, v in sorted(zip(degs, verts))]
            pos = [0] * n
            for i, v in enumerate(order):
                pos[v] = i
            core_adj = [0] * size
            for i, v in enumerate(order):
                row = 0
                m = adj[v] & mask
                while m:
                    bit = m & -m
                    row |= BIT[pos[bit.bit_length() - 1]]
                    m ^= bit
                core_adj[i] = row
            total += alpha_core(core_adj, (1 << size) - 1, avg_deg < 3)
        else:
            total += alpha_core(adj, mask, avg_deg < 3)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    idx = 1
    for _ in range(nums[0]):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[idx]
            v = nums[idx + 1]
            idx += 2
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(str(n - alpha_graph(adj, n)))
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
