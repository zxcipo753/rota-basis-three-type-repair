"""Exact integral flows for grouped Rota arrays. All indices are zero based."""

from collections import deque


class Dinic:
    def __init__(self, order):
        self.adj = [[] for _ in range(order)]

    def add(self, x, y, cap):
        edge = [y, cap, None]
        back = [x, 0, edge]
        edge[2] = back
        self.adj[x].append(edge)
        self.adj[y].append(back)
        return edge

    def run(self, source, sink):
        total = 0
        while True:
            layer = [-1] * len(self.adj)
            layer[source] = 0
            queue = deque([source])
            while queue:
                x = queue.popleft()
                for y, cap, _ in self.adj[x]:
                    if cap and layer[y] < 0:
                        layer[y] = layer[x] + 1
                        queue.append(y)
            if layer[sink] < 0:
                return total
            cursor = [0] * len(layer)

            def send(x, limit):
                if x == sink:
                    return limit
                while cursor[x] < len(self.adj[x]):
                    edge = self.adj[x][cursor[x]]
                    y, cap, back = edge
                    if cap and layer[y] == layer[x] + 1:
                        got = send(y, min(limit, cap))
                        if got:
                            edge[1] -= got
                            back[1] += got
                            return got
                    cursor[x] += 1
                return 0

            while got := send(source, 10**18):
                total += got


def ceildiv(a, b):
    return -(-a // b)


def support(n, v, sizes, mode=0):
    r = len(sizes)
    columns = [[] for _ in sizes]
    if mode == 1 and len(set(sizes)) == 2:
        small = [j for j, m in enumerate(sizes) if m == min(sizes)]
        large = [j for j, m in enumerate(sizes) if m == max(sizes)]
        u = r - v
        d, rem = divmod(len(large) * (n - v * max(sizes)), n)
        positions = [0, 0]
        for x in range(n):
            hi = d + int(x < rem)
            for i, (ids, count) in enumerate(((small, u - hi), (large, hi))):
                for k in range(count):
                    columns[ids[(positions[i] + k) % len(ids)]].append(x)
                positions[i] += count
        return columns
    if mode == 0:
        pos = 0
        for j, m in enumerate(sizes):
            s = n - v * m
            columns[j] = [(pos + k) % n for k in range(s)]
            pos += s
        return columns
    # Balance incidence in every size class. Different tie orders give switches.
    degree = [0] * n
    import random

    rng = random.Random(mode)
    for j, m in enumerate(sizes):
        tie = list(range(n))
        rng.shuffle(tie)
        chosen = sorted(tie, key=degree.__getitem__)[: n - v * m]
        for x in chosen:
            degree[x] += 1
        columns[j] = chosen
    assert len(set(degree)) == 1
    return columns


def allocation(a, b, c, lam, sizes, columns):
    n = a + b + c
    v = b // lam
    u = len(sizes) - v
    t = a - u * lam
    demands = [(a + b) * m - lam * n for m in sizes]
    if t < 0 or min(demands) < 0:
        return None
    source = n + len(sizes)
    sink = source + 1
    net = Dinic(sink + 1)
    for x in range(n):
        net.add(source, x, t)
    edges = []
    for j, (m, s) in enumerate(zip(sizes, columns)):
        net.add(n + j, sink, demands[j])
        edges.append([net.add(x, n + j, m - lam) for x in s])
    if net.run(source, sink) != n * t:
        return None
    return [[lam + edge[2][1] for edge in col] for col in edges]


def envelope(a, b, c, lam, sizes):
    n = a + b + c
    v = b // lam
    u = len(sizes) - v
    t = a - u * lam
    if u < 1 or t < 0 or min(sizes) < lam:
        return False
    ss = [n - v * m for m in sizes]
    if any(s < a or (a + b) * m < lam * n for s, m in zip(ss, sizes)):
        return False
    if u == 1:
        return len(set(sizes)) == 1 and a <= min(sizes)
    if len(set(sizes)) == 1:
        return True
    if len(set(sizes)) > 2:
        return True
    q, hi = min(sizes), max(sizes)
    h = sizes.count(hi)
    d, rem = divmod(h * (n - v * hi), n)
    goal = h * ((a + b) * hi - lam * n)
    for upper in (False, True):

        def f(e):
            return min(t, e * (hi - lam)) if upper else max(0, t - (u - e) * (q - lam))

        bound = (n - rem) * f(d) + rem * f(d + 1)
        if (upper and goal > bound) or (not upper and goal < bound):
            return False
    return True


def sizesets(n, r, lo, hi):
    if r == 0:
        if n == 0:
            yield ()
        return
    for k in range(max(lo, n - (r - 1) * hi), min(hi, n // r) + 1):
        for tail in sizesets(n - k, r - 1, k, hi):
            yield (k,) + tail


def candidates(a, b, c, arbitrary=False):
    n = a + b + c
    for lam in range(1, b + 1):
        if b % lam:
            continue
        v = b // lam
        low = max(lam, ceildiv(lam * n, a + b))
        high = (n - a) // v
        if high < low:
            continue
        for r in range(max(v + 1, ceildiv(n, high)), min(v + a // lam, n // low) + 1):
            q, h = divmod(n, r)
            balanced = (q,) * (r - h) + (q + 1,) * h
            options = sizesets(n, r, low, high) if arbitrary else (balanced,)
            for sizes in options:
                if envelope(a, b, c, lam, sizes):
                    yield lam, sizes


def find(triple, arbitrary=False, orientation="all", tries=1):
    x, y, z = sorted(triple)
    orders = (
        ((z, x, y),)
        if orientation == "fixed"
        else tuple(
            dict.fromkeys(
                ((z, x, y), (y, x, z), (z, y, x), (x, y, z), (y, z, x), (x, z, y))
            )
        )
    )
    for a, b, c in orders:
        for lam, ms in candidates(a, b, c, arbitrary):
            for mode in range(tries):
                cols = support(a + b + c, b // lam, ms, mode)
                weights = allocation(a, b, c, lam, ms, cols)
                if weights is not None:
                    return (a, b, c), lam, ms, mode
    return None


def hall_cut(a, b, c, lam, sizes, cols):
    """Return a violated group subset and the two sides, or None."""
    n = a + b + c
    t = a - (len(sizes) - b // lam) * lam
    row = [[] for _ in range(n)]
    for j, g in enumerate(cols):
        for x in g:
            row[x].append(j)
    for mask in range(1 << len(sizes)):
        selected = {j for j in range(len(sizes)) if mask >> j & 1}
        lhs = sum((a + b) * sizes[j] - lam * n for j in selected)
        rhs = sum(min(t, sum(sizes[j] - lam for j in E if j in selected)) for E in row)
        if lhs > rhs:
            return sorted(selected), lhs, rhs
    return None


def switched_exact(a, b, c, lam, sizes):
    """Memory-bounded exhaustive support-pattern criterion for small parameters."""
    from itertools import combinations

    n = a + b + c
    r = len(sizes)
    v = b // lam
    u = r - v
    if not envelope(a, b, c, lam, sizes):
        return None
    pats = list(combinations(range(r), u))
    rem = [n - v * m for m in sizes]
    counts = []

    def choose(i, left):
        if not left:
            if any(rem):
                return None
            cols = [[] for _ in sizes]
            x = 0
            for E, k in zip(pats, counts):
                for j in E:
                    cols[j].extend(range(x, x + k))
                x += k
            return cols if allocation(a, b, c, lam, sizes, cols) is not None else None
        if i == len(pats):
            return None
        E = pats[i]
        low = 0
        high = min(
            [left]
            + [rem[j] for j in E]
            + [left - rem[j] for j in range(r) if j not in E]
        )
        forced = {rem[j] for j in E if all(j not in f for f in pats[i + 1 :])}
        if len(forced) > 1:
            return None
        if forced:
            low = max(low, next(iter(forced)))
            high = min(high, next(iter(forced)))
        for k in range(high, low - 1, -1):
            counts.append(k)
            for j in E:
                rem[j] -= k
            result = choose(i + 1, left - k)
            for j in E:
                rem[j] += k
            counts.pop()
            if result is not None:
                return result
        return None

    return choose(0, n)
