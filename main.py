import os

BIT = [1 << i for i in range(40)]


def mis(mask, adj):
    """Maximum independent set size of the subgraph induced by mask.

    Tomita-style branch and bound: maximum clique on the complement graph,
    with a greedy colouring bound.  Colouring the complement is partitioning
    this graph into cliques, so a colour class is grown by intersecting
    adjacency masks.  Vertices are relabelled by increasing degree (when the
    graph is not dense) so the lowest set bit is always a good pick.
    """
    offset = 0
    # Reduction loop: isolated vertices and leaves are always taken.
    while True:
        verts = []
        deg = [0] * 40
        deg_sum = 0
        iso = 0
        leaf = -1
        leaf_nb = 0
        mm = mask
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            verts.append(v)
            nb = adj[v] & mask
            d = nb.bit_count()
            deg[v] = d
            deg_sum += d
            if d == 0:
                iso |= b
            elif d == 1 and leaf < 0:
                leaf = v
                leaf_nb = nb
        if iso:
            offset += iso.bit_count()
            mask &= ~iso
            if not mask:
                return offset
            continue
        if leaf >= 0:
            offset += 1
            mask &= ~(BIT[leaf] | leaf_nb)
            if not mask:
                return offset
            continue
        break

    k = len(verts)
    if deg_sum <= 14 * k:
        verts.sort(key=deg.__getitem__)
        bit = [0] * 40
        for i, v in enumerate(verts):
            bit[v] = BIT[i]
        ladj = []
        for v in verts:
            nb = adj[v] & mask
            m2 = 0
            while nb:
                b = nb & -nb
                nb ^= b
                m2 |= bit[b.bit_length() - 1]
            ladj.append(m2)
        full = (1 << k) - 1
        order_inc = range(k)
    else:
        ladj = adj
        full = mask
        order_inc = sorted(verts, key=deg.__getitem__)

    # Greedy incumbent: take vertices in increasing degree order.
    cnt = 0
    blocked = 0
    for v in order_inc:
        b = BIT[v]
        if not blocked & b:
            cnt += 1
            blocked |= ladj[v] | b
    best = [cnt]
    bit_of = BIT

    def expand(P, cur):
        order = []
        colors = []
        oa = order.append
        ca = colors.append
        color = 0
        uncolored = P
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                uncolored &= ~b
                oa(v)
                ca(color)
                avail &= ladj[v] & ~b
        for i in range(len(order) - 1, -1, -1):
            if cur + colors[i] <= best[0]:
                return
            v = order[i]
            b = bit_of[v]
            newP = P & ~ladj[v] & ~b
            if newP:
                expand(newP, cur + 1)
            elif cur + 1 > best[0]:
                best[0] = cur + 1
            P &= ~b

    expand(full, 0)
    return offset + best[0]


def solve_graph(n, adj):
    color = [-1] * n
    total = 0
    for s in range(n):
        if color[s] >= 0:
            continue
        # BFS one component, 2-colouring it at the same time.
        comp = []
        color[s] = 0
        stack = [s]
        bip = True
        while stack:
            v = stack.pop()
            comp.append(v)
            nb = adj[v]
            while nb:
                b = nb & -nb
                u = b.bit_length() - 1
                nb ^= b
                if color[u] < 0:
                    color[u] = color[v] ^ 1
                    stack.append(u)
                elif color[u] == color[v]:
                    bip = False
        if bip:
            # Minimum vertex cover = maximum matching (Koenig).
            match_r = [-1] * n

            def try_k(v, vis):
                nb = adj[v]
                while nb:
                    b = nb & -nb
                    u = b.bit_length() - 1
                    nb ^= b
                    if vis[u]:
                        continue
                    vis[u] = True
                    if match_r[u] < 0 or try_k(match_r[u], vis):
                        match_r[u] = v
                        return True
                return False

            for v in comp:
                if color[v] == 0:
                    try_k(v, [False] * n)
            total += sum(1 for x in match_r if x >= 0)
        else:
            mask = 0
            for v in comp:
                mask |= BIT[v]
            total += len(comp) - mis(mask, adj)
    return total


def main():
    name = [f for f in os.listdir("/input") if f.endswith(".in")][0]
    with open("/input/" + name, "rb") as f:
        data = f.read()
    if len(data) > 60000:
        # Every token is a value in 0..1560; a dict lookup in C beats int().
        table = {str(v).encode(): v for v in range(1561)}
        nums = list(map(table.__getitem__, data.split()))
    else:
        nums = list(map(int, data.split()))
    out = []
    i = 1
    for _ in range(nums[0]):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        seg = nums[i:i + 2 * m]
        i += 2 * m
        it = iter(seg)
        for u, v in zip(it, it):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        out.append(str(solve_graph(n, adj)))
    os.makedirs("/output", exist_ok=True)
    with open("/output/" + name[:-3] + ".out", "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
