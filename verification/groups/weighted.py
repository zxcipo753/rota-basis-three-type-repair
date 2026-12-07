"""Weighted mixed bases. Each certificate is completed and all physical rows are recovered."""

from functools import lru_cache
from random import Random
from arithmetic import Ring, identity, basis
from matroid_bundles import partition


def block_sizes(n):
    return [n // 3 + (i >= 3 - n % 3) for i in range(3)]


def skew_ok(a, b, c):
    k = block_sizes(a + b + c)
    if min(k) < b:
        return False
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            twice = a * (k[i] + k[j] - k[3 - i - j])
            if not 2 * b * k[i] <= twice <= 2 * k[i] * k[j]:
                return False
    return True


def allocate(supplies, demands, edges):
    # Integral capacitated transportation by augmenting paths; lower bounds are preassigned.
    N = len(supplies)
    M = len(demands)
    source = N + M
    sink = source + 1
    D = sink + 1
    adj = [{} for _ in range(D)]

    def edge(x, y, c):
        adj[x][y] = c
        adj[y][x] = 0

    needs = supplies.copy()
    caps = demands.copy()
    for i, j, lo, hi in edges:
        assert lo <= hi
        needs[i] -= lo
        caps[j] -= lo
        edge(i, N + j, hi - lo)
    assert min(needs + caps) >= 0
    for i, x in enumerate(needs):
        edge(source, i, x)
    for j, x in enumerate(caps):
        edge(N + j, sink, x)
    flow = 0
    while flow < sum(needs):
        prev = {source: -1}
        q = [source]
        for x in q:
            if sink in prev:
                break
            for y, cap in adj[x].items():
                if cap and y not in prev:
                    prev[y] = x
                    q.append(y)
        assert sink in prev
        path = []
        y = sink
        while y != source:
            x = prev[y]
            path.append((x, y))
            y = x
        inc = min(adj[x][y] for x, y in path)
        for x, y in path:
            adj[x][y] -= inc
            adj[y][x] += inc
        flow += inc
    return {(i, j): lo + adj[N + j][i] for i, j, lo, hi in edges}


def slots(labels, amounts, k, width):
    word = [j for j, w in zip(labels, amounts) for _ in range(w)]
    assert len(word) == k * width and max(amounts, default=0) <= k
    return [word[i::k] for i in range(k)]


def weights(a, b, c, ind, mode):
    n = a + b + c
    if mode == "three":
        k = block_sizes(n)
        assert skew_ok(a, b, c)
        P = [list(range(sum(k[:i]), sum(k[: i + 1]))) for i in range(3)]
        ax = [[j for j in range(n) if j not in p] for p in P]
        v = 1
        edges = [(j, i, b, k[i]) for i, p in enumerate(ax) for j in p]
        w = allocate([a] * n, [a * x for x in k], edges)
        bweight = b
    else:
        u, v = mode
        h = u + v
        assert n % h == a % u == b % v == 0
        k = [n // h] * h
        assert a // u <= k[0] and b // v <= k[0]
        ax = [[j for j in range(n) if (j // k[0] - i) % h < u] for i in range(h)]
        w = {(j, i): a // u for i, p in enumerate(ax) for j in p}
        bweight = b // v
    Bs = partition([(j, z) for j in range(n, 2 * n) for z in range(v)], ax, ind)
    out = []
    for i, (p, d) in enumerate(zip(ax, Bs)):
        assert len(p + d) == n and ind(tuple(p + d))
        x = slots(p, [w[j, i] for j in p], k[i], a)
        y = slots(d, [bweight] * len(d), k[i], b)
        out.extend(z + t for z, t in zip(x, y))
    return out


def linear(R, frames):
    @lru_cache(maxsize=12000)
    def test(labels):
        n = len(frames[0])
        rows = [list(frames[i]) for i in labels]
        pos = 0
        if len(rows) > n:
            return False
        if len(rows) == n:
            return bool(R.det(rows))
        for j in range(n):
            p = next((k for k in range(pos, len(rows)) if rows[k][j]), None)
            if p is None:
                continue
            rows[pos], rows[p] = rows[p], rows[pos]
            for k in range(pos + 1, len(rows)):
                a, b = rows[pos][j], rows[k][j]
                if b:
                    for l in range(j + 1, n):
                        rows[k][l] = R.add(
                            R.mul(a, rows[k][l]), R.neg(R.mul(b, rows[pos][l]))
                        )
                    rows[k][j] = 0
            pos += 1
            if pos == len(rows):
                break
        return pos == len(rows)

    return lambda ids: test(tuple(sorted(ids)))


def row_factor(cols, k):
    n = len(cols)
    used = [set(c) for c in cols]
    for row in range(k):
        match = {}

        def augment(i, seen):
            for y in sorted(used[i]):
                if y in seen:
                    continue
                seen.add(y)
                if y not in match or augment(match[y], seen):
                    match[y] = i
                    return True
            return False

        for i in range(n):
            assert augment(i, set())
        assert len(match) == n
        for y, i in match.items():
            used[i].remove(y)
    assert not any(used)


def check(a, b, c, ind, mode):
    n = a + b + c
    prefix = weights(a, b, c, ind, mode)
    end = partition(
        [(j, z) for j in range(2 * n, 3 * n) for z in range(c)], prefix, ind
    )
    arrays = [x + y for x, y in zip(prefix, end)]
    assert all(len(col) == len(set(col)) == n and ind(tuple(col)) for col in arrays)
    for i, k in enumerate((a, b, c)):
        row_factor([[j for j in col if j // n == i] for col in arrays], k)
    return prefix


def vamos():
    # The rank-four Vamos matroid plus two coloops, with three labelled bases.
    forbidden = {
        frozenset(t)
        for t in [(0, 1, 2, 3), (0, 1, 4, 5), (0, 1, 6, 7), (2, 3, 4, 5), (2, 3, 6, 7)]
    }

    def rank4(s):
        return len(s) <= 4 and frozenset(s) not in forbidden

    frames = [(0, 2, 4, 6, 8, 9), (1, 3, 5, 7, 8, 9), (0, 1, 4, 6, 8, 9)]

    def ind(ids):
        x = [frames[j // 6][j % 6] for j in ids]
        return len(x) == len(set(x)) and rank4({y for y in x if y < 8})

    check(2, 2, 2, ind, (1, 1))
    print("Vamos plus two coloops, all 6 columns and 6 rows verified")


if __name__ == "__main__":
    rng = Random(931)
    for field in (0, 2, 4, 16, 1000003):
        R = Ring(field)
        count = 0
        for a, b, c, mode in [
            (4, 1, 4, "three"),
            (5, 1, 5, "three"),
            (8, 3, 8, "three"),
            (7, 3, 6, (1, 1)),
            (4, 2, 2, (1, 1)),
            (5, 2, 3, (1, 1)),
            (6, 2, 7, (2, 1)),
            (8, 3, 6, "three"),
        ]:
            n = a + b + c
            A = identity(n)
            B = basis(R, n, rng)
            pref = None
            for C in (identity(n), basis(R, n, rng)):
                z = check(a, b, c, linear(R, A + B + C), mode)
                if pref is not None:
                    assert z == pref
                pref = z
                count += 1
        print("weighted", field, count, "physical arrays", flush=True)
    for b in range(1, 61):
        for a in range(2 * b + 2, 2 * b + 120):
            assert skew_ok(a, b, a)
    vamos()
