# Minimum vertex cover via maximum independent set (answer = N - alpha).
#
# Per graph: adjacency as int bitmasks, split into components, take
# degree <= 1 vertices into the set (deleting them and their neighbour),
# solve bipartite cores in polynomial time by Koenig's theorem
# (alpha = core size - maximum matching), near-regular sparse cores by
# branch-and-reduce with degree-2 folding, and every other core as a
# maximum clique problem on the complement with a Tomita-style
# colouring branch and bound.  Before that search the core is
# relabelled in the order of a greedy clique cover whose classes are
# extended by maximum common neighbourhood: the search's own greedy
# colouring then reproduces that tight cover at the root and inherits
# the vertex priority in every subproblem, which cuts the node count
# by roughly a third on regular graphs.  Inside the search only
# vertices coloured above the current bound are recorded (colour
# cutoff), packed with their colour into one int per vertex.
import os

BIT = [1 << i for i in range(40)]


def greedy_lb(adj, mask, verts, BIT=BIT):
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
    return best


def cover_order(adj, mask, BIT=BIT):
    """Vertex order from a greedy clique cover of the core.

    Each class starts at the highest-degree vertex among the first
    four remaining (a cheap sample beats both first-fit and a full
    maximum-degree scan) and is extended with the candidate sharing
    the most neighbours with the rest of the candidate set.
    """
    order = []
    colours = []
    colour = 0
    rem = mask
    while rem:
        colour += 1
        cand = rem
        first = True
        while cand:
            if first:
                first = False
                v = -1
                best_deg = -1
                m = rem
                for _ in range(4):
                    if not m:
                        break
                    lsb = m & -m
                    u = lsb.bit_length() - 1
                    m ^= lsb
                    d = (adj[u] & rem).bit_count()
                    if d > best_deg:
                        best_deg = d
                        v = u
            else:
                v = -1
                best_deg = -1
                m = cand
                while m:
                    lsb = m & -m
                    u = lsb.bit_length() - 1
                    m ^= lsb
                    d = (adj[u] & cand).bit_count()
                    if d > best_deg:
                        best_deg = d
                        v = u
            order.append(v)
            colours.append(colour)
            rem &= ~BIT[v]
            cand &= adj[v]
    return order, colours


def alpha_mcs(adj, mask, edges, mode, BIT=BIT):
    """Exact independence number by complement max-clique search.

    Mode 1 relabels in clique-cover order (near-regular cores),
    mode 2 in increasing degree order (irregular cores, where the
    cover order is actively harmful), mode 0 keeps the labels.
    """
    root_colours = None
    if mode:
        if mode == 1:
            order, root_colours = cover_order(adj, mask)
        else:
            verts = []
            m = mask
            while m:
                lsb = m & -m
                verts.append(lsb.bit_length() - 1)
                m ^= lsb
            order = [v for _, v in sorted(
                ((adj[v] & mask).bit_count(), v) for v in verts)]
        size = len(order)
        pos = [0] * 40
        for i, v in enumerate(order):
            pos[v] = i
        core_adj = [0] * size
        if edges is not None and len(edges) <= 3 * size:
            whole = size == len(adj)
            for e in edges:
                u = e >> 6
                v = e & 63
                if whole or (mask & BIT[u] and mask & BIT[v]):
                    a = pos[u]
                    b = pos[v]
                    core_adj[a] |= BIT[b]
                    core_adj[b] |= BIT[a]
        else:
            for i, v in enumerate(order):
                row = 0
                m = adj[v] & mask
                while m:
                    lsb = m & -m
                    row |= BIT[pos[lsb.bit_length() - 1]]
                    m ^= lsb
                core_adj[i] = row
        adj = core_adj
        mask = (1 << size) - 1
        verts = list(range(size))
    else:
        verts = []
        m = mask
        while m:
            lsb = m & -m
            verts.append(lsb.bit_length() - 1)
            m ^= lsb
    best = greedy_lb(adj, mask, verts)
    if mode:
        comp = [mask ^ row ^ BIT[i] for i, row in enumerate(adj)]
    else:
        comp = [0] * 40
        for v in verts:
            comp[v] = mask ^ adj[v] ^ BIT[v]

    def expand(mask, depth, adj=adj, comp=comp, BIT=BIT):
        nonlocal best
        limit = best - depth
        if mask.bit_count() <= limit:
            return
        # Greedy colouring of the complement: partition mask into
        # cliques of the original graph, colours 1, 2, ...  Only
        # vertices coloured above the limit can still be branched
        # on, so only those are recorded, packed as v | colour << 6.
        order = []
        app = order.append
        colour = 0
        rem = mask
        while rem and colour < limit:
            colour += 1
            cand = rem
            while cand:
                lsb = cand & -cand
                rem ^= lsb
                cand &= adj[lsb.bit_length() - 1]
        while rem:
            colour += 1
            tag = colour << 6
            cand = rem
            while cand:
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                rem ^= lsb
                cand &= adj[v]
                app(v | tag)
        if colour <= limit:
            return
        rest = mask
        for x in reversed(order):
            if depth + (x >> 6) <= best:
                return
            v = x & 63
            rest ^= BIT[v]
            new = rest & comp[v]
            if new:
                expand(new, depth + 1)
            elif depth + 1 > best:
                best = depth + 1

    if root_colours is None:
        expand(mask, 0)
    elif root_colours[-1] > best:
        # The clique cover that produced the relabelling is exactly
        # the root colouring, so branch on it without recolouring.
        rest = mask
        packed = [i | (c << 6) for i, c in enumerate(root_colours)
                  if c > best]
        for x in reversed(packed):
            if (x >> 6) <= best:
                break
            v = x & 63
            rest ^= BIT[v]
            new = rest & comp[v]
            if new:
                expand(new, 1)
            elif best < 1:
                best = 1
    return best


def alpha_sparse(adj, mask, BIT=BIT):
    """Branch-and-reduce for sparse cores, with degree-2 folding.

    A degree <= 1 vertex is taken; a degree-2 vertex in a triangle
    removes the whole triangle for one set vertex; a degree-2 vertex
    whose neighbours are non-adjacent is folded with them into one
    vertex, dropping alpha by exactly one.  Otherwise branch on a
    maximum-degree vertex, pruned by the clique-cover bound.
    """
    verts = []
    m = mask
    while m:
        lsb = m & -m
        verts.append(lsb.bit_length() - 1)
        m ^= lsb
    best = greedy_lb(adj, mask, verts)

    def rec(adj, mask, cur):
        nonlocal best
        while True:
            if not mask:
                if cur > best:
                    best = cur
                return
            if cur + mask.bit_count() <= best:
                return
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
    """Alpha of mask if bipartite (Koenig), else None.

    Two-colours by bitmask frontier expansion; a same-side neighbour
    proves an odd cycle.  Maximum matching from the smaller side in
    increasing degree order: greedy pre-matching, then Kuhn
    augmenting paths for the leftovers.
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
    return matching_alpha(adj, left, right, mask)


def matching_alpha(adj, left, right, mask):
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


def alpha_graph(adj, n, edges, BIT=BIT):
    total = 0
    remaining = (1 << n) - 1
    deg = [0] * 40
    while remaining:
        # One connected component, by bitmask frontier expansion,
        # two-coloured on the way: a same-side neighbour proves the
        # component non-bipartite, otherwise the sides are kept for
        # the Koenig matching below at no extra cost.
        lsb = remaining & -remaining
        comp = lsb
        left = lsb
        right = 0
        bipartite = True
        frontier = lsb
        frontier_is_left = True
        while frontier:
            neighbours = 0
            f = frontier
            while f:
                bit = f & -f
                neighbours |= adj[bit.bit_length() - 1]
                f ^= bit
            if bipartite and neighbours & (left if frontier_is_left
                                            else right):
                bipartite = False
            frontier = neighbours & remaining & ~comp
            if frontier_is_left:
                right |= frontier
            else:
                left |= frontier
            comp |= frontier
            frontier_is_left = not frontier_is_left
        remaining &= ~comp

        # Degree <= 1 reduction with a leaf queue; deg[] stays exact
        # for the vertices that survive into the core.
        if comp == (1 << n) - 1:
            verts = range(n)
            deg = [row.bit_count() for row in adj]
        else:
            verts = []
            m = comp
            while m:
                bit = m & -m
                v = bit.bit_length() - 1
                m ^= bit
                verts.append(v)
                deg[v] = (adj[v] & comp).bit_count()
        queue = [v for v in verts if deg[v] <= 1]
        core = comp
        while queue:
            v = queue.pop()
            if not core & BIT[v] or deg[v] > 1:
                continue
            nb = adj[v] & core
            total += 1
            removed = nb | BIT[v]
            core &= ~removed
            m = removed
            while m:
                bit = m & -m
                u = bit.bit_length() - 1
                m ^= bit
                w = adj[u] & core
                while w:
                    bit2 = w & -w
                    x = bit2.bit_length() - 1
                    w ^= bit2
                    deg[x] -= 1
                    if deg[x] == 1:
                        queue.append(x)
        if not core:
            continue
        if bipartite:
            total += matching_alpha(adj, left & core, right & core, core)
            continue
        size = core.bit_count()
        degs = [deg[v] for v in verts if core & BIT[v]]
        avg_deg = sum(degs) / size
        spread = max(degs) - min(degs)
        if avg_deg <= 3.5:
            # Leaf removal can leave a bipartite core inside a
            # non-bipartite component; that case is worth the test
            # exactly when the core is sparse.
            bip = alpha_bipartite(adj, core)
            if bip is not None:
                total += bip
                continue
        if avg_deg <= 3.5 and spread <= 2 and min(degs) <= 2:
            # Folding wins where degree-2 vertices exist; a cubic
            # core has none and the cover-ordered search is faster.
            total += alpha_sparse(adj, core)
        elif size >= 20 and spread <= 3 and avg_deg <= 8:
            total += alpha_mcs(adj, core, edges, 1)
        elif size >= 20 and spread >= 4 and avg_deg <= 10:
            total += alpha_mcs(adj, core, edges, 2)
        else:
            total += alpha_mcs(adj, core, edges, 0)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    idx = 1
    bit = BIT
    for _ in range(nums[0]):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        edges = []
        app = edges.append
        s = nums[idx:idx + 2 * m]
        idx += 2 * m
        for u, v in zip(s[::2], s[1::2]):
            adj[u] |= bit[v]
            adj[v] |= bit[u]
            app(u << 6 | v)
        answers.append(str(n - alpha_graph(adj, n, edges)))
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
