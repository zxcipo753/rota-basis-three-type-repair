"""Construct physical row incidences by matroid partition; check each output column."""

from random import Random
from functools import lru_cache
from math import gcd, comb
from arithmetic import Ring, basis, identity


def partition(tokens, fixed, ind):
    bins = [[] for _ in fixed]
    owner = {}
    for item in tokens:
        queue = [item]
        pred = {item: None}
        found = False
        for x in queue:
            for i, B in enumerate(bins):
                if owner.get(x) == i:
                    continue
                vals = [y[0] for y in B]
                if ind(tuple(fixed[i]) + tuple(vals) + (x[0],)):
                    end = (i, x)
                    found = True
                    break
                for j, y in enumerate(B):
                    if y in pred:
                        continue
                    if ind(tuple(fixed[i]) + tuple(vals[:j] + vals[j + 1 :]) + (x[0],)):
                        queue.append(y)
                        pred[y] = (x, i)
            if found:
                break
        assert found
        i, x = end
        while True:
            bins[i].append(x)
            owner[x] = i
            info = pred[x]
            if info is None:
                break
            parent, j = info
            bins[j].remove(x)
            x = parent
            i = j
    return [[x[0] for x in B] for B in bins]


def construct(a, b, c, ind):
    g = gcd(a, b)
    u = a // g
    v = b // g
    h = u + v
    n = a + b + c
    assert n % h == 0
    k = n // h
    # Distinct integer labels, including when the represented vectors coincide.
    fixed = [[j for j in range(n) if (j // k - i) % h < u] for i in range(h)]
    Bs = partition([(j, t) for j in range(n, 2 * n) for t in range(v)], fixed, ind)
    prefix = []
    for ax, by in zip(fixed, Bs):
        assert len(ax) == k * u and len(by) == k * v and ind(tuple(ax + by))
        packets = [ax[i * u : (i + 1) * u] + by[i * v : (i + 1) * v] for i in range(k)]
        for i in range(k):
            prefix.append(sum((packets[(i + j) % k] for j in range(g)), []))
    assert all(
        sum(j in col for col in prefix) == (a if j < n else b) for j in range(2 * n)
    )
    return prefix


def solve(a, b, c, R, rng):
    n = a + b + c
    A = identity(n)
    B = basis(R, n, rng)
    for C in [identity(n), basis(R, n, rng)]:
        frames = A + B + C

        @lru_cache(maxsize=18000)
        def independent(labels):
            cols = [list(frames[j]) for j in labels]
            k = len(cols)
            if k > n:
                return False
            if k == n:
                return bool(R.det(cols))
            for i in range(k):
                for j in range(i, n):
                    p = next((l for l in range(i, k) if cols[l][j]), None)
                    if p is None:
                        continue
                    cols[i], cols[p] = cols[p], cols[i]
                    for col in cols:
                        col[i], col[j] = col[j], col[i]
                    pivot = cols[i][i]
                    for l in range(i + 1, k):
                        t = cols[l][i]
                        if not t:
                            continue
                        for q in range(i + 1, n):
                            cols[l][q] = R.add(
                                R.mul(pivot, cols[l][q]), R.neg(R.mul(t, cols[i][q]))
                            )
                        cols[l][i] = 0
                    break
                else:
                    return False
            return True

        def ind(xs):
            return independent(tuple(sorted(xs)))

        pref = construct(a, b, c, ind)
        if C == A:
            template = pref
        assert pref == template
        end = partition(
            [(j, t) for j in range(2 * n, 3 * n) for t in range(c)], pref, ind
        )
        for fixed, last in zip(pref, end):
            assert len(set(last)) == c and len(fixed) == a + b
            assert sum(j < n for j in fixed) == a and ind(tuple(fixed + last))
        assert all(sum(j in z for z in end) == c for j in range(2 * n, 3 * n))
        independent.cache_clear()


def integral_example():
    n = 6
    P = [[comb(i, j) if j <= i else 0 for j in range(n)] for i in range(n)]
    T = [[sum(x * y for x, y in zip(r, s)) for r in P] for s in P]
    B = [[sum(x * y for x, y in zip(r, s)) for r in T] for s in T]
    from itertools import combinations
    from arithmetic import minor

    R = Ring(0)
    vals = [
        minor(R, B, I, J)
        for I in combinations(range(n), 2)
        for J in combinations(range(n), 2)
    ]
    assert R.det(B) == 1 and min(vals) > 1
    print("unimodular rank six, minimum two-minor", min(vals))


if __name__ == "__main__":
    rng = Random(413)
    for fld in (0, 2, 4, 16, 1000003):
        for a, b, c in (
            (1, 1, 2),
            (2, 2, 2),
            (3, 3, 2),
            (4, 4, 2),
            (2, 2, 4),
            (2, 3, 5),
            (2, 4, 3),
        ):
            solve(a, b, c, Ring(fld), rng)
        print("matroid partition", fld, "14 complete arrays", flush=True)
    integral_example()
