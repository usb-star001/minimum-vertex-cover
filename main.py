import os
import sys

BIT = [1 << i for i in range(256)]


def greedy_lb(ladj, mask):
    # min-degree greedy independent set size (lower bound on MIS)
    deg = [0] * len(ladj)
    mm = mask
    while mm:
        b = mm & -mm
        v = b.bit_length() - 1
        mm ^= b
        deg[v] = (ladj[v] & mask).bit_count()
    cnt = 0
    m = mask
    while m:
        best_v = -1
        best_d = 1000
        mm = m
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            d = deg[v]
            if d < best_d:
                best_d = d
                best_v = v
                if d <= 1:
                    break
        cnt += 1
        rem = (BIT[best_v] | ladj[best_v]) & m
        mm = rem
        while mm:
            b = mm & -mm
            u = b.bit_length() - 1
            mm ^= b
            nb = ladj[u] & m & ~rem
            while nb:
                b2 = nb & -nb
                w = b2.bit_length() - 1
                nb ^= b2
                deg[w] -= 1
        m &= ~rem
    return cnt


def color_bound(adj, mask):
    # greedy clique-cover count: upper bound on MIS size
    cnt = 0
    q = mask
    while q:
        cnt += 1
        avail = q
        while avail:
            lsb = avail & -avail
            v = lsb.bit_length() - 1
            q ^= lsb
            avail &= adj[v]
    return cnt


def mis_bb(adj, mask, cur, best):
    # branch-and-reduce MIS with degree-2 folding (sparse graphs)
    while True:
        if not mask:
            return cur if cur > best else best
        red = -1
        fold = None
        max_v = -1
        max_d = -1
        mm = mask
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            nb = adj[v] & mask
            d = nb.bit_count()
            if d <= 1:
                red = v
                break
            if d == 2:
                a = (nb & -nb).bit_length() - 1
                b = (nb ^ BIT[a]).bit_length() - 1
                if adj[a] & BIT[b]:
                    red = v
                else:
                    fold = (v, a, b)
                break
            if d > max_d:
                max_d = d
                max_v = v
        if red >= 0:
            cur += 1
            mask &= ~(BIT[red] | adj[red])
            continue
        if fold is not None:
            v, a, b = fold
            adj = list(adj)
            w = len(adj)
            adj.append(0)
            nw = ((adj[a] | adj[b]) & mask) & ~(BIT[a] | BIT[b] | BIT[v])
            adj[w] = nw
            mm2 = nw
            while mm2:
                lsb = mm2 & -mm2
                u = lsb.bit_length() - 1
                mm2 ^= lsb
                adj[u] |= BIT[w]
            mask = (mask & ~(BIT[a] | BIT[b] | BIT[v])) | BIT[w]
            cur += 1
            continue
        break
    # component split
    lsb = mask & -mask
    comp = 0
    frontier = lsb
    while frontier:
        comp |= frontier
        nxt = 0
        mm = frontier
        while mm:
            bb = mm & -mm
            v = bb.bit_length() - 1
            mm ^= bb
            nxt |= adj[v]
        frontier = nxt & mask & ~comp
    if comp != mask:
        rest = mask & ~comp
        a1 = mis_bb(adj, comp, 0, greedy_lb(adj, comp))
        a2 = mis_bb(adj, rest, 0, greedy_lb(adj, rest))
        tot = cur + a1 + a2
        return tot if tot > best else best
    if cur + color_bound(adj, mask) <= best:
        return best
    v = max_v
    b = mis_bb(adj, mask & ~(BIT[v] | adj[v]), cur + 1, best)
    if b > best:
        best = b
    b = mis_bb(adj, mask ^ BIT[v], cur, best)
    if b > best:
        best = b
    return best


def mis_sparse(adj0, verts):
    k = len(verts)
    lpos = {}
    for i, v in enumerate(verts):
        lpos[v] = i
    adj = [0] * k
    for i, v in enumerate(verts):
        m = 0
        mm = adj0[v]
        while mm:
            b = mm & -mm
            u = b.bit_length() - 1
            mm ^= b
            m |= BIT[lpos[u]]
        adj[i] = m
    mask = (1 << k) - 1
    return mis_bb(adj, mask, 0, greedy_lb(adj, mask))


def mis_bbmc(adj0, verts):
    # maximum clique on the complement graph (bitset Tomita), = MIS size
    k = len(verts)
    deg = [adj0[v].bit_count() for v in verts]
    idx = sorted(range(k), key=deg.__getitem__)
    loc = [verts[i] for i in idx]
    lpos = [0] * 40
    for i, v in enumerate(loc):
        lpos[v] = i
    full = (1 << k) - 1
    cadj = [0] * k
    ladj = [0] * k
    keep = [0] * k
    for i, v in enumerate(loc):
        nb = 0
        mm = adj0[v]
        while mm:
            b = mm & -mm
            u = b.bit_length() - 1
            mm ^= b
            nb |= BIT[lpos[u]]
        ladj[i] = nb
        c = full & ~BIT[i] & ~nb
        cadj[i] = c
        keep[i] = ~(c | BIT[i])
    best = [greedy_lb(ladj, full)]

    def expand(rsize, p, cadj=cadj, keep=keep, BIT=BIT, best=best):
        if rsize + p.bit_count() <= best[0]:
            return
        order = []
        append = order.append
        q = p
        color = 0
        while q:
            color += 1
            avail = q
            base = color << 6
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                append(base | v)
                q ^= lsb
                avail &= keep[v]
        for code in reversed(order):
            if rsize + (code >> 6) <= best[0]:
                return
            v = code & 63
            newp = p & cadj[v]
            if newp:
                expand(rsize + 1, newp)
            elif rsize + 1 > best[0]:
                best[0] = rsize + 1
            p ^= BIT[v]

    expand(0, full)
    return best[0]


def bipartite_mvc(adj, verts, mask):
    # MVC size via Koenig if component is bipartite, else -1
    left_mask = 0
    seen = 0
    start = verts[0]
    frontier = BIT[start]
    seen |= frontier
    left_mask |= frontier
    parity = 1
    while frontier:
        nxt = 0
        mm = frontier
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            nb = adj[v] & mask
            if nb & frontier:
                return -1
            nxt |= nb
        nxt &= ~seen
        if not nxt:
            break
        parity ^= 1
        if parity:
            left_mask |= nxt
        seen |= nxt
        frontier = nxt
    # Kuhn maximum matching from the left side
    match_r = [-1] * 40

    def try_k(u, used):
        mm = adj[u] & mask
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            if used[v]:
                continue
            used[v] = True
            if match_r[v] < 0 or try_k(match_r[v], used):
                match_r[v] = u
                return True
        return False

    matching = 0
    mm = left_mask
    while mm:
        lsb = mm & -mm
        u = lsb.bit_length() - 1
        mm ^= lsb
        if try_k(u, [False] * 40):
            matching += 1
    return matching


def solve_graph(n, adj):
    active = 0
    for i in range(n):
        if adj[i]:
            active |= BIT[i]
    total = 0
    remaining = active
    while remaining:
        lsb = remaining & -remaining
        comp = 0
        frontier = lsb
        while frontier:
            comp |= frontier
            nxt = 0
            mm = frontier
            while mm:
                b = mm & -mm
                v = b.bit_length() - 1
                mm ^= b
                nxt |= adj[v]
            frontier = nxt & remaining & ~comp
        remaining &= ~comp
        verts = []
        mm = comp
        while mm:
            b = mm & -mm
            verts.append(b.bit_length() - 1)
            mm ^= b
        k = len(verts)
        if k == 1:
            continue
        if k == 2:
            total += 1
            continue
        e2 = 0
        for v in verts:
            e2 += (adj[v] & comp).bit_count()
        if e2 == k * (k - 1):
            total += k - 1
            continue
        bres = bipartite_mvc(adj, verts, comp)
        if bres >= 0:
            total += bres
            continue
        if e2 <= 4 * k:
            total += k - mis_sparse(adj, verts)
        else:
            total += k - mis_bbmc(adj, verts)
    return total


def main():
    data = None
    out_path = None
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    in_name = None
    for nm in names:
        if nm.endswith(".in"):
            in_name = nm
            break
    if in_name is not None:
        with open("/input/" + in_name, "rb") as f:
            data = f.read()
        out_path = "/output/" + in_name[:-3] + ".out"
    else:
        data = sys.stdin.buffer.read()
    if not data:
        return
    nums = list(map(int, data.split()))
    if not nums:
        return
    t = nums[0]
    pos = 1
    answers = []
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(str(solve_graph(n, adj)))
    text = "\n".join(answers)
    if answers:
        text += "\n"
    if out_path is not None:
        with open(out_path, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
