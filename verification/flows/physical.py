"""Physical-array reconstruction with exact independent-set oracles in direct sums."""

import sys
from pathlib import Path
from random import Random
from collections import Counter
from functools import lru_cache
from uv import support, allocation, find
from families import equilateral

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "groups"))
from arithmetic import Ring, basis, identity
from matroid_bundles import partition


def check_weights(t, lam, sizes, cols, ws):
    a, b, c = t
    n = sum(t)
    v = b // lam
    u = len(sizes) - v
    assert b % lam == 0 and sum(sizes) == n and len(ws) == len(cols) == len(sizes)
    num = [0] * n
    mass = [0] * n
    for m, g, w in zip(sizes, cols, ws):
        assert len(set(g)) == len(g) == len(w) == n - v * m
        assert sum(w) == a * m
        for x, z in zip(g, w):
            assert 0 <= x < n and lam <= z <= m
            num[x] += 1
            mass[x] += z
    assert num == [u] * n and mass == [a] * n


def rank_vectors(vec, R):
    if not vec:
        return 0
    rows = [list(v) for v in vec]
    i = 0
    for k in range(len(rows[0])):
        p = next((h for h in range(i, len(rows)) if rows[h][k]), None)
        if p is None:
            continue
        rows[i], rows[p] = rows[p], rows[i]
        inv = R.inv(rows[i][k])
        for h in range(i + 1, len(rows)):
            if rows[h][k]:
                f = R.neg(R.mul(rows[h][k], inv))
                for l in range(k, len(rows[h])):
                    rows[h][l] = R.add(rows[h][l], R.mul(f, rows[i][l]))
        i += 1
        if i == len(rows):
            break
    return i


def oracle(n, kind, seed):
    rng = Random(seed)
    # Four frames A,B,C,C'. A and B are the same for the two completions.
    frames = [[] for _ in range(4)]
    local = []
    at = 0
    if kind == "Vamos":
        bad = {(0, 1, 2, 3), (0, 1, 4, 5), (0, 1, 6, 7), (2, 3, 4, 5), (2, 3, 6, 7)}

        def vrank(z):
            e = tuple(sorted(set(z)))
            return 3 if len(e) == 4 and e in bad else min(4, len(e))

        local.append(vrank)
        for f, part in zip(
            frames, [(0, 2, 4, 6), (1, 3, 5, 7), (0, 2, 4, 6), (1, 2, 4, 7)]
        ):
            f.extend((0, j) for j in part)
        at = 4
    while at < n:
        dim = min(4 if n > 10 or kind == "Vamos" else n, n - at)
        R = Ring(2 if kind == "Vamos" else kind)
        lab = len(local)
        local.append(lru_cache(maxsize=1200)(lambda z, R=R: rank_vectors(z, R)))
        for i, frm in enumerate(frames):
            mat = identity(dim) if i in (0, 2) else basis(R, dim, rng)
            frm.extend((lab, v) for v in mat)
        at += dim
    labels = sum(frames, [])

    @lru_cache(maxsize=1300)
    def rank(ids):
        buckets = {}
        for x in ids:
            k, v = labels[x]
            buckets.setdefault(k, []).append(v)
        return sum(local[k](tuple(sorted(z))) for k, z in buckets.items())

    def ind(ids):
        if len(ids) > n or len(ids) != len(set(ids)):
            return False
        return rank(tuple(sorted(ids))) == len(ids)

    return ind, lambda ids: rank(tuple(sorted(ids)))


def slots(g, ws, m, k):
    out = [[] for _ in range(m)]
    i = 0
    for x, w in zip(g, ws):
        for _ in range(w):
            out[i % m].append(x)
            i += 1
    assert i == m * k and all(len(set(z)) == len(z) == k for z in out)
    return out


def factor(cols, labels, k):
    n = len(cols)
    labels = set(labels)
    left = [set(c) & labels for c in cols]
    rows = []
    for _ in range(k):
        match = {}

        def take(i, seen):
            for y in sorted(left[i]):
                if y in seen:
                    continue
                seen.add(y)
                if y not in match or take(match[y], seen):
                    match[y] = i
                    return True
            return False

        for i in range(n):
            assert take(i, set())
        row = [None] * n
        for y, i in match.items():
            left[i].remove(y)
            row[i] = y
        assert set(row) == labels and len(row) == len(labels) == n
        rows.append(row)
    assert not any(left)
    return rows


def plan(t, force=None):
    if force:
        return equilateral(*force)
    oriented, lam, ms, mode = find(t, tries=12)
    a, b, c = oriented
    cols = support(sum(t), b // lam, ms, mode)
    return oriented, lam, ms, cols, allocation(a, b, c, lam, ms, cols)


def run_plan(spec, kind, seed, all_subsets=False):
    t, lam, ms, cols, ws = spec
    check_weights(*spec)
    a, b, c = t
    n = sum(t)
    ind, rank = oracle(n, kind, seed)
    v = b // lam
    bs = partition([(y, k) for y in range(n, 2 * n) for k in range(v)], cols, ind)
    assert Counter(y for g in bs for y in g) == Counter({i: v for i in range(n, 2 * n)})
    pref = []
    for m, g, w, bg in zip(ms, cols, ws, bs):
        assert len(g + bg) == n and ind(tuple(g + bg))
        acol = slots(g, w, m, a)
        bcol = slots(bg, [lam] * len(bg), m, b)
        pref.extend(i + j for i, j in zip(acol, bcol))
    assert all(ind(tuple(z)) for z in pref)
    fixed = factor(pref, range(n), a) + factor(pref, range(n, 2 * n), b)
    for last in (2, 3):
        end = list(range(last * n, (last + 1) * n))
        if all_subsets:
            for m in range(1 << n):
                W = [y for i, y in enumerate(end) if m >> i & 1]
                assert sum(rank(z + W) - len(z) for z in pref) >= c * len(W)
        cc = partition([(y, k) for y in end for k in range(c)], pref, ind)
        cols_full = [x + y for x, y in zip(pref, cc)]
        rows = fixed + factor(cols_full, end, c)
        assert len(rows) == n and all(len(z) == n for z in rows)
        for i, col in enumerate(zip(*rows)):
            assert set(col) == set(cols_full[i]) and len(set(col)) == n and ind(col)
    return 2


def four(kind):
    # (8,2,3,3) uses two rank-eight minor problems of type (2,3,3).
    n = 16
    k = 8
    ind, _ = oracle(n, kind, 741)
    A = list(range(n))
    fixed = [A[:k], A[k:]]
    parts = [
        partition([(x, 0) for x in range(j * n, (j + 1) * n)], fixed, ind)
        for j in range(1, 4)
    ]
    result = []
    for h in range(2):
        physical = [p[h] for p in parts]
        # plan may permute colours: (3,2,3) or another valid orientation.
        spec = plan((2, 3, 3))
        t, lam, ms, cols, ws = spec
        left = [0, 1, 2]
        order = []
        for count in t:
            j = next(j for j in left if (2, 3, 3)[j] == count)
            order.append(j)
            left.remove(j)
        labels = sum((physical[j] for j in order), [])

        def minor(ids):
            return ind(tuple(fixed[h]) + tuple(labels[j] for j in ids))

        a, b, c = t
        bs = partition(
            [(x, z) for x in range(k, 2 * k) for z in range(b // lam)], cols, minor
        )
        pref = []
        for size, g, w, bg in zip(ms, cols, ws, bs):
            pref.extend(
                l + r
                for l, r in zip(
                    slots(g, w, size, a), slots(bg, [lam] * len(bg), size, b)
                )
            )
        cs = partition(
            [(x, z) for x in range(2 * k, 3 * k) for z in range(c)], pref, minor
        )
        result.extend(fixed[h] + [labels[x] for x in l + r] for l, r in zip(pref, cs))
    rows = sum(
        (
            factor(result, range(j * n, (j + 1) * n), z)
            for j, z in enumerate((8, 2, 3, 3))
        ),
        [],
    )
    assert all(
        set(col) == set(result[i]) and ind(col) for i, col in enumerate(zip(*rows))
    )


def ordinary_mixed(t, kind, seed):
    # Common flag in the vector summands; a transversal of all four legs in V8.
    n = sum(t)
    rng = Random(seed)
    R = Ring(2 if kind == "Vamos" else kind)
    frames = []
    for color in range(3):
        vec = []
        for x in range(n):
            column = [0] * n
            column[x] = 1
            for i in range(4 if kind == "Vamos" else 0, x):
                column[i] = rng.randrange(R.q) if R.q else rng.randrange(-3, 4)
            vec.append(tuple(column))
        frames.append(vec)

    def independent(ids):
        if kind != "Vamos":
            return rank_vectors([frames[col][j] for col, j in ids], R) == len(ids)
        bad = {(0, 1, 2, 3), (0, 1, 4, 5), (0, 1, 6, 7), (2, 3, 4, 5), (2, 3, 6, 7)}
        legs = [
            2 * j + int(col == 1 or (col == 2 and j % 2)) for col, j in ids if j < 4
        ]
        vectors = [frames[col][j][4:] for col, j in ids if j >= 4]
        return (
            len(legs) == len(set(legs)) <= 4
            and tuple(sorted(legs)) not in bad
            and rank_vectors(vectors, R) == len(vectors)
        )

    colors = [col for col, k in enumerate(t) for _ in range(k)]
    assert all(independent([(col, j) for j in range(n)]) for col in range(3))
    rows = [[(col, (i + j) % n) for j in range(n)] for i, col in enumerate(colors)]
    assert all(len(set(row)) == n for row in rows)
    assert all(independent(col) for col in zip(*rows))
    return True
