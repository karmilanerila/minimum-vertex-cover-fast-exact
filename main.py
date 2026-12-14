import os
import sys

sys.setrecursionlimit(10000)


def clique_alpha(adj, comp):
    """Maximum independent set size of one component, solved as a maximum
    clique in the complement graph with greedy-colouring bounds.
    Vertices are renumbered by ascending degree so the colouring pass
    meets the most constrained vertices first."""
    verts = []
    m = comp
    while m:
        b = m & -m
        verts.append(b.bit_length() - 1)
        m ^= b
    verts.sort(key=lambda v: (adj[v] & comp).bit_count())
    n = len(verts)
    pos = {v: i for i, v in enumerate(verts)}
    cadj = [0] * n
    for i, v in enumerate(verts):
        mm = comp & ~adj[v] & ~(1 << v)
        nb = 0
        while mm:
            b = mm & -mm
            nb |= 1 << pos[b.bit_length() - 1]
            mm ^= b
        cadj[i] = nb

    best = 0
    for s in range(6 if n > 6 else n):
        cand = cadj[s]
        size = 1
        while cand:
            b = cand & -cand
            size += 1
            cand &= cadj[b.bit_length() - 1]
        if size > best:
            best = size
    cand = (1 << n) - 1
    size = 0
    while cand:
        b = cand & -cand
        size += 1
        cand &= cadj[b.bit_length() - 1]
    if size > best:
        best = size
    # Greedy clique always taking the highest-degree candidate left
    # (equivalently a minimum-degree independent set in the original
    # graph); on these sizes it usually lands on the optimum, which
    # makes the colouring bound prune almost everything else.
    cand = (1 << n) - 1
    size = 0
    while cand:
        bv = -1
        bd = -1
        mm = cand
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            d = (cadj[v] & cand).bit_count()
            if d > bd:
                bd = d
                bv = v
        size += 1
        cand &= cadj[bv]
    if size > best:
        best = size

    def expand(size, cand):
        nonlocal best
        order = []
        bound = []
        rest = cand
        colour = 0
        while rest:
            colour += 1
            avail = rest
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                bound.append(colour)
                rest &= ~b
                avail &= ~b
                avail &= ~cadj[v]
        for i in range(len(order) - 1, -1, -1):
            if size + bound[i] <= best:
                return
            v = order[i]
            nxt = cand & cadj[v]
            if nxt:
                expand(size + 1, nxt)
            elif size + 1 > best:
                best = size + 1
            cand &= ~(1 << v)

    expand(0, (1 << n) - 1)
    return best


def bipartite_alpha(adj, comp):
    """Alpha via Koenig's theorem when the component is bipartite,
    otherwise None. Colouring is a bitmask frontier expansion and the
    matching is plain augmenting paths (components here are small)."""
    colour0 = 0
    colour1 = 0
    rest = comp
    while rest:
        seed = rest & -rest
        rest &= ~seed
        colour0 |= seed
        frontier = seed
        side = 0
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            nxt &= comp
            if side == 0:
                if nxt & colour0:
                    return None
                frontier = nxt & ~colour1
                colour1 |= frontier
            else:
                if nxt & colour1:
                    return None
                frontier = nxt & ~colour0
                colour0 |= frontier
            rest &= ~frontier
            side ^= 1

    match_r = [-1] * len(adj)
    seen = [0] * len(adj)
    stamp = [0]

    def augment(v):
        nb = adj[v] & colour1
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            nb ^= b
            if seen[u] == stamp[0]:
                continue
            seen[u] = stamp[0]
            if match_r[u] < 0 or augment(match_r[u]):
                match_r[u] = v
                return True
        return False

    matching = 0
    m = colour0
    while m:
        b = m & -m
        stamp[0] += 1
        if augment(b.bit_length() - 1):
            matching += 1
        m ^= b
    return comp.bit_count() - matching


def alpha(adj, alive):
    """Exact independence number of the subgraph induced by `alive`.

    Reductions first: isolated and leaf vertices are forced, a degree-2
    vertex in a triangle is forced, and any other degree-2 vertex is
    folded into its two neighbours. What survives has minimum degree
    at least three and is split into components, each finished either
    by bipartite matching (sparse components) or by the complement
    clique search."""
    forced = 0
    while True:
        action = None
        mm = alive
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            nb = adj[v] & alive
            d = nb.bit_count()
            if d <= 2:
                action = (v, nb, d)
                break
        if action is None:
            break
        v, nb, d = action
        if d == 0:
            forced += 1
            alive &= ~(1 << v)
        elif d == 1:
            forced += 1
            alive &= ~(1 << v)
            alive &= ~nb
        else:
            a = (nb & -nb).bit_length() - 1
            b = (nb ^ (1 << a)).bit_length() - 1
            if adj[a] >> b & 1:
                forced += 1
                alive &= ~(1 << v)
                alive &= ~nb
            else:
                new_nb = (adj[a] | adj[b]) & alive
                new_nb &= ~((1 << v) | (1 << a) | (1 << b))
                adj = adj[:]
                new_id = len(adj)
                adj.append(new_nb)
                mm = new_nb
                while mm:
                    bb = mm & -mm
                    adj[bb.bit_length() - 1] |= 1 << new_id
                    mm ^= bb
                forced += 1
                alive &= ~((1 << v) | (1 << a) | (1 << b))
                alive |= 1 << new_id

    total = forced
    rest = alive
    while rest:
        seed = rest & -rest
        seen = seed
        frontier = seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & rest & ~seen
            seen |= frontier
        rest &= ~seen
        cn = seen.bit_count()
        if cn <= 2:
            total += 1
            continue
        deg_sum = 0
        mm = seen
        while mm:
            b = mm & -mm
            deg_sum += (adj[b.bit_length() - 1] & seen).bit_count()
            mm ^= b
        if deg_sum <= 6 * cn:
            ba = bipartite_alpha(adj, seen)
            if ba is not None:
                total += ba
                continue
        total += clique_alpha(adj, seen)
    return total


def solve_batch(data):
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
        for _ in range(m):
            u = nums[idx]
            v = nums[idx + 1]
            idx += 2
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        alive = 0
        for i in range(n):
            if adj[i]:
                alive |= 1 << i
        if alive:
            cover = alive.bit_count() - alpha(adj, alive)
        else:
            cover = 0
        out.append(str(cover))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = [x for x in os.listdir(in_dir) if x.endswith(".in")]
    except OSError:
        names = []
    if not names:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.buffer.write(solve_batch(data))
        return
    names.sort()
    for name in names:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = solve_batch(data)
        out_path = os.path.join(out_dir, name[:-3] + ".out")
        with open(out_path, "wb") as fh:
            fh.write(result)
        os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
