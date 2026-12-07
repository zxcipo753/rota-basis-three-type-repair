"""Ordinary singleton as the axes. Glued auxiliary matrices for the coefficient lemma."""

from functools import lru_cache
from itertools import combinations
from random import Random
from arithmetic import Ring, random_matrix, sign


def local_factors(R, U, k):
    rows = tuple(range(2 * k + 1))
    tables = []
    for miss in rows:
        J = tuple(j for j in rows if j != miss)
        terms = []
        for S in combinations(J, k):
            T = tuple(j for j in J if j not in S)
            v = R.det(tuple(tuple(U[j][g] for j in S) for g in range(k)))
            w = R.det(tuple(tuple(U[j][g] for j in T) for g in range(k, 2 * k)))
            val = R.sign(R.mul(v, w), sign(S + T))
            if val:
                terms.append((S, val))
        tables.append(terms)
    return tables


def contract(R, tables, target):
    @lru_cache(maxsize=35000)
    def rec(i, goal):
        if i == len(tables):
            return int(not any(goal))
        total = 0
        for S, v, step in tables[i]:
            if all(x >= step for j, x in enumerate(goal) if j in S):
                rem = tuple(x - step if j in S else x for j, x in enumerate(goal))
                if all(x <= bound for x, bound in zip(rem, remaining[i + 1])):
                    total = R.add(total, R.mul(v, rec(i + 1, rem)))
        return total

    remaining = [[0] * len(target) for _ in range(len(tables) + 1)]
    for i in reversed(range(len(tables))):
        remaining[i] = [
            remaining[i + 1][j]
            + max((step for S, v, step in tables[i] if j in S), default=0)
            for j in range(len(target))
        ]
    z = rec(0, tuple(target))
    rec.cache_clear()
    return z


def local(R, k, m, seed):
    rng = Random(seed)
    U = [
        [rng.randrange(R.q) if R.q else rng.randrange(-1, 2) for j in range(2 * k)]
        for i in range(2 * k + 1)
    ]
    return glue_local(R, k, m, U)


def glue_local(R, k, m, U):
    raw = local_factors(R, U, k)
    factors = [[(S, v, 1) for S, v in tab] for tab in raw]
    rep = 2 * (m - k)
    if R.binary:
        step = 1
        while rep:
            if rep & 1:
                tab = []
                for S, v in raw[0]:
                    u = v
                    for _ in range(step.bit_length() - 1):
                        u = R.mul(u, u)
                    tab.append((S, u, step))
                factors.insert(0, tab)
            rep //= 2
            step *= 2
    else:
        factors = [factors[0]] * rep + factors
    return contract(R, factors, [k] + [m] * (2 * k))


if __name__ == "__main__":
    for fld in (2, 4, 16):
        R = Ring(fld)
        for k in (2, 3):
            assert all(local(R, k, 5, seed) == 0 for seed in range(32))
            print("fixed singleton examples", fld, k, 32, "zero coefficients")
