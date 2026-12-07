"""Explicit incidence matrices for composite equilaterals and the density estimate."""

from uv import allocation


def equi_core(q):
    # Each edge of K5 is a prototype axis. Repeat all ten, then add a balanced tail.
    r0 = 3 * q
    count, tail = divmod(r0, 10)
    pairs = [(i, j) for i in range(5) for j in range(i + 1, 5) for _ in range(count)]
    pairs.extend(((2 * k) % 5, (2 * k + 1) % 5) for k in range(tail))
    if q == 3:
        pairs = [(i, j) for i in range(5) for j in range(i + 1, 5) if (i, j) != (3, 4)]
    groups = [[x for x, e in enumerate(pairs) if i in e] for i in range(5)]
    widths = [3 * q - len(g) for g in groups]
    # A prototype represents p real labels. Solve the same transportation with
    # row sum 3q, group mass q*m and per-edge lower bound q.
    from uv import Dinic

    n = len(pairs)
    source = n + 5
    sink = source + 1
    net = Dinic(sink + 1)
    for x in range(n):
        net.add(source, x, q)
    edges = []
    for i, (g, m) in enumerate(zip(groups, widths)):
        net.add(n + i, sink, q * (m - len(g)))
        edges.append([net.add(x, n + i, m - q) for x in g])
    if net.run(source, sink) != n * q:
        return None
    return widths, groups, [[q + e[2][1] for e in es] for es in edges]


def equilateral(p, q):
    assert p >= 3 and p % 2 and q >= 3
    widths, prototype, weights = equi_core(q)
    sizes = widths.copy()
    groups = [[i * 3 * q + x for i in range(p) for x in g] for g in prototype]
    ws = [v * p for v in weights]
    m = p * q
    for _ in range((p - 3) // 2):
        for j in range(3):
            sizes.append(2 * q)
            groups.append(list(range(j * m, (j + 1) * m)))
            ws.append([2 * q] * m)
    return (m, m, m), q, sizes, groups, ws


def overlap_support(a, b, c, v, u):
    """Reserve rows containing every pair of packets; complete the incidence degrees."""
    n = a + b + c
    r = u + v
    q, h = divmod(n, r)
    ms = [q + int(i < h) for i in range(r)]
    g = [[] for _ in ms]
    width = u // 2
    packets = [list(range(i, min(i + width, r))) for i in range(0, r, width)]
    L = n // (4 * (len(packets) * (len(packets) - 1) // 2))
    x = 0
    for j, J in enumerate(packets):
        for K in packets[:j]:
            row = J + K
            row += (sorted(set(range(r)) - set(row)))[: u - len(row)]
            for i in row:
                g[i].extend(range(x, x + L))
            x += L
    cursor = 0
    for i, m in enumerate(ms):
        count = n - v * m - len(g[i])
        assert 0 <= count <= n - x
        g[i].extend(x + (cursor + k) % (n - x) for k in range(count))
        cursor += count
    return ms, g


def boundary(b, y, z):
    """A two/three-column construction at z=2b or 2b+1 in an odd strict triangle."""
    n = b + y + z
    D = z - 2 * b
    k = y - b - D
    h = 3 if k == 1 else 1
    assert b >= 6 and D in (0, 1) and 1 <= k <= b and k % 2
    r = (n - h) // 2
    u = r - b
    small = r - h
    s = y + D
    cols = []
    ws = []
    rem_deg = [u] * n
    rem_mass = [(k + h) // 2] * n
    for j in range(h):
        g = list(range(j * s, (j + 1) * s))
        assert max(g) < n
        w = [3 - int(i < 3 * D) for i in range(s)]
        cols.append(g)
        ws.append(w)
        for x, z0 in zip(g, w):
            rem_deg[x] -= 1
            rem_mass[x] -= z0 - 1
    # Split high and low incidences into right vertices of degree small. Each
    # proper edge colour supplies one small group with exactly its required mass.
    assert all(0 <= w <= d <= small for w, d in zip(rem_mass, rem_deg))
    tokens = []
    for kind in (1, 0):
        items = [
            x
            for x in range(n)
            for _ in range(rem_mass[x] if kind else rem_deg[x] - rem_mass[x])
        ]
        assert len(items) % small == 0
        tokens.extend((kind, items[i : i + small]) for i in range(0, len(items), small))
    # Regularize with dummy right vertices so each perfect matching meets all
    # real right vertices and can be removed without increasing the next bound.
    filler = [x for x, d in enumerate(rem_deg) for _ in range(small - d)]
    tokens.extend((-1, filler[j : j + small]) for j in range(0, len(filler), small))
    assert len(tokens) == n
    bags = [dict() for _ in range(n)]
    for j, (_, items) in enumerate(tokens):
        for x in items:
            bags[j][x] = bags[j].get(x, 0) + 1
    for _ in range(small):
        own = {}

        def aug(j, seen):
            for x in bags[j]:
                if x in seen:
                    continue
                seen.add(x)
                if x not in own or aug(own[x], seen):
                    own[x] = j
                    return True
            return False

        for j in range(n):
            assert aug(j, set())
        gg = []
        ww = []
        for x, j in own.items():
            bags[j][x] -= 1
            if not bags[j][x]:
                del bags[j][x]
            kind = tokens[j][0]
            if kind >= 0:
                gg.append(x)
                ww.append(1 + kind)
        cols.append(gg)
        ws.append(ww)
    return (y, b, z), 1, [3] * h + [2] * small, cols, ws


def even_four(a, b, c):
    n = a + b + c
    q, h = divmod(n, 4)
    ms = [q + int(j < h) for j in range(4)]
    L = n // 6 - 1
    pairs = [(i, j) for i in range(4) for j in range(i + 1, 4) for _ in range(L)]
    degrees = [n - 2 * m - 3 * L for m in ms]
    while sum(degrees):
        i, j = sorted(range(4), key=lambda k: -degrees[k])[:2]
        assert degrees[j] > 0
        pairs.append((i, j))
        degrees[i] -= 1
        degrees[j] -= 1
    g = [[x for x, e in enumerate(pairs) if j in e] for j in range(4)]
    return (a, b, c), b // 2, ms, g, allocation(a, b, c, b // 2, ms, g)
