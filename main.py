import os

# Minimum vertex cover, exact, for batches of graphs with N <= 40.
# Answer per graph is summed over connected components.  Bipartite
# components use Koenig's theorem (minimum cover = maximum matching).
# Other components use one of three exact maximum-independent-set
# searches (cover = component size - independent set size), chosen by
# size and density:
#   * dense/medium: Tomita-style maximum clique search on the
#     complement graph with a greedy colouring bound;
#   * large sparse: branch-and-reduce (degree-0/1 reductions,
#     degree-2 branching, greedy clique-cover bound) with degrees
#     computed for all vertices at once via packed byte fields;
#   * small sparse: the same branch-and-reduce with a plain scan.

# ---- packed-degree tables (built lazily, only for the sparse search) ----
_PACK = None


def _build_pack_tables():
    # _BYTE_PACK[b]: byte b's bits spread into 8-bit fields (0/1 each).
    byte_pack = [0, 1]
    inpack = [0, 128]
    for i in range(1, 8):
        byte_pack = byte_pack + [x + (1 << (8 * i)) for x in byte_pack]
        inpack = inpack + [x + (128 << (8 * i)) for x in inpack]
    all128 = sum(128 << (8 * i) for i in range(8))
    sent = [all128 ^ x for x in inpack]  # 128 in fields whose bit is absent
    tab_ld = bytes(1 if i <= 1 else (2 if i == 2 else 0) for i in range(256))
    tab_max = bytes(i if i < 128 else 0 for i in range(256))
    return byte_pack, sent, tab_ld, tab_max


def matching_size(adj, left, right):
    # Maximum bipartite matching, left -> right.  Greedy maximal matching
    # first (free neighbours tracked as a mask), then Kuhn augmentations
    # for the left vertices left unmatched.
    match_r = [-1] * 40
    free_right = right
    unmatched = []
    m = left
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        free = adj[v] & free_right
        if free:
            b = free & -free
            match_r[b.bit_length() - 1] = v
            free_right ^= b
        else:
            unmatched.append(v)

    def augment(v, seen):
        f = adj[v] & right & ~seen
        while f:
            b = f & -f
            u = b.bit_length() - 1
            f ^= b
            seen |= b
            w = match_r[u]
            if w < 0 or augment(w, seen):
                match_r[u] = v
                return True
        return False

    size = right.bit_count() - free_right.bit_count()
    for v in unmatched:
        if augment(v, 0):
            size += 1
    return size


def greedy_best(adj, verts):
    # verts: [(degree, vertex)] ascending.  Two greedy independent sets.
    best = 0
    for seq in (verts, verts[::-1]):
        chosen = 0
        cnt = 0
        for _, v in seq:
            if not adj[v] & chosen:
                chosen |= 1 << v
                cnt += 1
        if cnt > best:
            best = cnt
    return best


def mis_tomita(adj, comp, verts, best, deg_sum):
    # Maximum independent set = maximum clique of the complement graph.
    # Branch and bound with greedy colouring of the complement (colour
    # classes are cliques of the original graph).  The colouring
    # extracts high labels first, so relabelling can tighten the bound
    # a lot: on irregular graphs of low-to-medium density, low-degree
    # vertices get high labels; on near-regular graphs of average
    # degree 4 to 6.5, vertices are labelled by the order in which a
    # repeated maximum-degree removal deletes them (last deleted,
    # highest label).  Relabelling hurts on dense graphs, where the
    # search is already small, so it is skipped there.
    size = len(verts)
    spread = verts[-1][0] - verts[0][0]
    order = None
    if size >= 32 and spread <= 2 and 8 * size <= 2 * deg_sum <= 13 * size:
        deg = [0] * 40
        buckets = [0] * 41
        for d, v in verts:
            deg[v] = d
            buckets[d] |= 1 << v
        alive = comp
        order = []
        maxd = verts[-1][0]
        while alive:
            while not buckets[maxd]:
                maxd -= 1
            b = buckets[maxd] & -buckets[maxd]
            v = b.bit_length() - 1
            buckets[maxd] ^= b
            alive ^= b
            order.append(v)
            nb = adj[v] & alive
            while nb:
                lsb = nb & -nb
                u = lsb.bit_length() - 1
                nb ^= lsb
                buckets[deg[u]] ^= lsb
                deg[u] -= 1
                buckets[deg[u]] |= lsb
    elif spread >= 3 and deg_sum <= 10 * size:
        order = [v for _, v in verts[::-1]]  # highest degree -> label 0
    if order is not None:
        new = [0] * 40
        for i, v in enumerate(order):
            new[v] = i
        nadj = [0] * len(order)
        for v in order:
            nb = adj[v] & comp
            mask = 0
            while nb:
                lsb = nb & -nb
                mask |= 1 << new[lsb.bit_length() - 1]
                nb ^= lsb
            nadj[new[v]] = mask
        adj = nadj
        comp = (1 << len(order)) - 1
        labels = range(len(order))
    else:
        labels = [v for _, v in verts]
    cadj = [0] * 40
    for v in labels:
        cadj[v] = comp & ~adj[v] & ~(1 << v)

    def colour_sort(p):
        order = []
        colours = []
        colour = 0
        rest = p
        while rest:
            colour += 1
            cand = rest
            while cand:
                v = cand.bit_length() - 1
                order.append(v)
                colours.append(colour)
                rest ^= 1 << v
                cand &= adj[v]
        return order, colours

    def expand(depth, p, order, colours):
        nonlocal best
        for i in range(len(order) - 1, -1, -1):
            if depth + colours[i] <= best:
                return
            v = order[i]
            newp = p & cadj[v]
            if newp:
                o2, c2 = colour_sort(newp)
                expand(depth + 1, newp, o2, c2)
            elif depth + 1 > best:
                best = depth + 1
            p ^= 1 << v

    order, colours = colour_sort(comp)
    if colours and colours[-1] > best:
        expand(0, comp, order, colours)
    return best


def mis_packed(adj, comp, verts, best):
    # Branch-and-reduce maximum independent set for large sparse
    # components.  Degrees of every vertex in the candidate mask are
    # computed in parallel: adjacency rows are packed into 8-bit
    # fields and summed through per-block subset tables, giving a
    # bytes object of degrees (128+ marks vertices outside the mask).
    global _PACK
    if _PACK is None:
        _PACK = _build_pack_tables()
    byte_pack, sent, tab_ld, tab_max = _PACK
    pa = [0] * 40
    for _, v in verts:
        a = adj[v] & comp
        pa[v] = (byte_pack[a & 255] | (byte_pack[(a >> 8) & 255] << 64)
                 | (byte_pack[(a >> 16) & 255] << 128)
                 | (byte_pack[(a >> 24) & 255] << 192)
                 | (byte_pack[(a >> 32) & 255] << 256))
    tabs = []
    for blk in range(0, 40, 5):
        tab = [0]
        for i in range(5):
            x = pa[blk + i]
            tab = tab + [y + x for y in tab]
        tabs.append(tab)
    t0, t1, t2, t3, t4, t5, t6, t7 = tabs

    def search(p, cur):
        nonlocal best
        while True:
            if not p:
                if cur > best:
                    best = cur
                return
            if cur + p.bit_count() <= best:
                return
            d = (t0[p & 31] + t1[(p >> 5) & 31] + t2[(p >> 10) & 31]
                 + t3[(p >> 15) & 31] + t4[(p >> 20) & 31]
                 + t5[(p >> 25) & 31] + t6[(p >> 30) & 31]
                 + t7[(p >> 35) & 31])
            s = (sent[p & 255] | (sent[(p >> 8) & 255] << 64)
                 | (sent[(p >> 16) & 255] << 128)
                 | (sent[(p >> 24) & 255] << 192)
                 | (sent[(p >> 32) & 255] << 256))
            degb = (d | s).to_bytes(40, "little")
            ldb = degb.translate(tab_ld)
            lv = ldb.find(1)
            if lv < 0:
                break
            # degree-0/1 reductions: take every current leaf (a leaf's
            # neighbour is then excluded); repeat for newly made leaves
            while lv >= 0:
                if (p >> lv) & 1:
                    cur += 1
                    p &= ~((1 << lv) | (adj[lv] & p))
                lv = ldb.find(1, lv + 1)
        # clique-cover bound: partition p into cliques; an independent
        # set takes at most one vertex from each
        limit = best - cur
        rest = p
        cover = 0
        while rest:
            cover += 1
            if cover > limit:
                break
            v = rest.bit_length() - 1
            rest ^= 1 << v
            cand = rest & adj[v]
            while cand:
                u = cand.bit_length() - 1
                rest ^= 1 << u
                cand &= adj[u]
        if cover <= limit:
            return
        # degree-2 branching: for v with non-adjacent neighbours a, b,
        # some maximum independent set contains v, or both a and b
        v = ldb.find(2)
        while v >= 0:
            nb = adj[v] & p
            a = (nb & -nb).bit_length() - 1
            nb2 = nb ^ (1 << a)
            b = (nb2 & -nb2).bit_length() - 1
            if not (adj[a] >> b) & 1:
                search(p & ~((1 << v) | (1 << a) | (1 << b)), cur + 1)
                kill = ((1 << v) | (1 << a) | (1 << b)
                        | adj[a] | adj[b]) & p
                search(p & ~kill, cur + 2)
                return
            v = ldb.find(2, v + 1)
        mb = degb.translate(tab_max)
        bv = mb.index(max(mb))
        bit = 1 << bv
        search(p & ~(bit | adj[bv]), cur + 1)
        search(p ^ bit, cur)

    search(comp, 0)
    return best


def mis_scan(adj, comp, best):
    # Same branch-and-reduce as mis_packed, with a plain degree scan;
    # used for small sparse components where packed tables would cost
    # more than the search.
    def search(p, cur):
        nonlocal best
        while True:
            if not p:
                if cur > best:
                    best = cur
                return
            if cur + p.bit_count() <= best:
                return
            bv = -1
            bd = -1
            deg2v = -1
            reduced = False
            mm = p
            while mm:
                lsb = mm & -mm
                v = lsb.bit_length() - 1
                mm ^= lsb
                nb = adj[v] & p
                d = nb.bit_count()
                if d <= 1:
                    cur += 1
                    p &= ~(lsb | nb)
                    reduced = True
                    break
                if d == 2 and deg2v < 0:
                    deg2v = v
                if d > bd:
                    bd = d
                    bv = v
            if not reduced:
                break
        limit = best - cur
        rest = p
        cover = 0
        while rest:
            cover += 1
            if cover > limit:
                break
            v = rest.bit_length() - 1
            rest ^= 1 << v
            cand = rest & adj[v]
            while cand:
                u = cand.bit_length() - 1
                rest ^= 1 << u
                cand &= adj[u]
        if cover <= limit:
            return
        if deg2v >= 0:
            nb = adj[deg2v] & p
            a = (nb & -nb).bit_length() - 1
            nb2 = nb ^ (1 << a)
            b = (nb2 & -nb2).bit_length() - 1
            if not (adj[a] >> b) & 1:
                search(p & ~((1 << deg2v) | (1 << a) | (1 << b)), cur + 1)
                kill = ((1 << deg2v) | (1 << a) | (1 << b)
                        | adj[a] | adj[b]) & p
                search(p & ~kill, cur + 2)
                return
        bit = 1 << bv
        search(p & ~(bit | adj[bv]), cur + 1)
        search(p ^ bit, cur)

    search(comp, 0)
    return best


def solve_graph(adj, n):
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    cover = 0
    while active:
        # one connected component, 2-coloured by BFS layers
        seed = active & -active
        part_a = seed
        part_b = 0
        seen = seed
        frontier = seed
        flip = False
        while frontier:
            nb = 0
            f = frontier
            while f:
                lsb = f & -f
                nb |= adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = nb & ~seen
            seen |= frontier
            if flip:
                part_a |= frontier
            else:
                part_b |= frontier
            flip = not flip
        comp = seen
        active &= ~comp
        bip = True
        for part in (part_a, part_b):
            mm = part
            while mm:
                lsb = mm & -mm
                if adj[lsb.bit_length() - 1] & part:
                    bip = False
                    break
                mm ^= lsb
            if not bip:
                break
        if bip:
            if part_a.bit_count() <= part_b.bit_count():
                cover += matching_size(adj, part_a, part_b)
            else:
                cover += matching_size(adj, part_b, part_a)
            continue
        size = comp.bit_count()
        verts = []
        deg_sum = 0
        mm = comp
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            d = (adj[v] & comp).bit_count()
            deg_sum += d
            verts.append((d, v))
        verts.sort()
        best = greedy_best(adj, verts)
        if deg_sum >= 4 * size:
            mis = mis_tomita(adj, comp, verts, best, deg_sum)
        elif size >= 24:
            mis = mis_packed(adj, comp, verts, best)
        else:
            mis = mis_scan(adj, comp, best)
        cover += size - mis
    return cover


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    pos = 1
    t = nums[0] if nums else 0
    bit = [1 << i for i in range(40)]
    out = []
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        seg = nums[pos:pos + 2 * m]
        pos += 2 * m
        for u, v in zip(seg[::2], seg[1::2]):
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        out.append(str(solve_graph(adj, n)))
    out_name = name.rsplit(".", 1)[0] + ".out" if "." in name else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(out))
        if out:
            fh.write("\n")


if __name__ == "__main__":
    main()
