"""Direct singleton private-pair sign with non-cyclic axes and two branches."""

from itertools import combinations
from random import Random
from arithmetic import Ring, basis, minor, sign
from singleton_sign import normal


def check(R, m, rng):
    n = 2 * m + 1
    idx = tuple(range(n))
    X = basis(R, n, rng)
    scans = 0
    for t in range(m):
        s = rng.randrange(m)
        H = idx[m:]
        T = set(rng.sample(H, m - t))
        D = tuple(sorted(T | set(rng.sample([j for j in range(m) if j != s], t))))
        E = tuple(j for j in idx if j not in D and j != s)
        eps = sign(D + E + (s,))
        q1 = min(T)
        q2 = min(set(H) - T)
        a = rng.randrange(n)
        cols = tuple(j for j in idx if j != a)
        mat = (X[1],) + X[1:] if t % 3 == 2 else X
        for k, k2, q in ((q1, s, q1), (s, q2, q2), (q1, q2, None)):
            val = 0
            for Q in combinations(cols, m):
                P = tuple(x for x in cols if x not in Q)
                v = R.mul(normal(R, mat, E, Q, k), normal(R, mat, D, P, k2))
                val = R.add(val, R.sign(v, sign(Q + P)))
            expected = (
                0
                if q is None
                else R.sign(
                    minor(R, mat, tuple(j for j in idx if j != q), cols),
                    eps * (-1) ** (m + q),
                )
            )
            assert val == expected
            scans += 1
    return scans


if __name__ == "__main__":
    rng = Random(8404)
    for q in (0, 2, 4, 16, 1000003):
        print(
            "private-pair sign",
            q,
            sum(check(Ring(q), m, rng) for m in (2, 3, 4)),
            "direct shuffles",
        )
