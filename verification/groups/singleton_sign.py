"""Exact singleton sign, pair minors, signed reduced assembly and literal rank-five LHS."""

from itertools import combinations, permutations, product
from random import Random
from arithmetic import Ring, basis, pick, identity, sign, minor, power


def axes(m, t, var=False):
    b = tuple(range(m))
    H = tuple(range(m, 2 * m + 1))
    rows = set(b + H)
    axes = [None] * (2 * m + 1)
    axes[m] = b
    eps = 1
    Tlist = []
    for s in b:
        U = {(s + j + 1) % m for j in range(t)}
        T = {H[(j + (s if var else 0)) % len(H)] for j in range(m - t)}
        Tlist.append(T)
        D = tuple(sorted(U | T))
        E = tuple(sorted(rows - set(D) - {s}))
        axes[s] = E
        axes[m + s + 1] = D
        eps *= sign(D + E + (s,))
    return axes, eps, Tlist


def normal(R, X, A, L, k):
    if k in A:
        return 0
    rows = tuple(i for i in range(len(X)) if i not in A and i != k)
    return R.sign(minor(R, X, rows, L), sign(tuple(A) + rows + (k,)))


def literal(R, X, A):
    m = (len(X) - 1) // 2
    allj = tuple(range(len(X)))
    total = 0
    nvec = {}

    def get(A, L):
        if (A, L) not in nvec:
            nvec[A, L] = tuple(normal(R, X, A, L, k) for k in allj)
        return nvec[A, L]

    for a in combinations(allj, m):
        bar = tuple(j for j in allj if j not in a)
        pairs = []
        for j in a:
            B = tuple(k for k in allj if k != j)
            pairs.append(
                [(Q, tuple(k for k in B if k not in Q)) for Q in combinations(B, m)]
            )
        for p in product(*pairs):
            sgn = sign(a + bar)
            for Q, P in p:
                sgn *= sign(Q + P)
            labels = [q for q, _ in p] + [a] + [p1 for _, p1 in p]
            vals = tuple(get(ax, L) for ax, L in zip(A, labels))
            total = R.add(total, R.sign(R.det(vals), sgn))
    return total


def collapsed(R, X, m, t, var=False):
    A, eps, Tlist = axes(m, t, var)
    n = len(X)
    H = tuple(range(m, n))
    idx = tuple(range(n))
    C = {
        (q, j): R.sign(
            minor(
                R, X, tuple(u for u in idx if u != q), tuple(u for u in idx if u != j)
            ),
            (-1) ** (q + j),
        )
        for q in H
        for j in idx
    }
    total = 0
    for a in combinations(idx, m):
        for r in H:
            rows = tuple(q for q in H if q != r)
            mat = tuple(
                tuple(R.sign(C[q, j], 1 if q in Tlist[s] else -1) for q in rows)
                for s, j in enumerate(a)
            )
            z = R.mul(minor(R, X, rows, a), R.det(mat))
            total = R.add(total, z)
    return R.sign(total, eps * (-1) ** (m * m + m * (m - 1) // 2))


def main():
    rng = Random(7005)
    for fld in (0, 2, 4, 16, 1000003):
        R = Ring(fld)
        count = brute = 0
        for m in range(1, 5):
            n = 2 * m + 1
            X = basis(R, n, rng)
            for Y in (X, (X[1],) + X[1:]):
                for t in range(m):
                    A, eps, _ = axes(m, t)
                    k = eps * (-1) ** (m * m + m * (m - 1) // 2 + t) * (2 * t + 1 - m)
                    want = R.sign(power(R, R.det(Y), m), 1 if k >= 0 else -1)
                    want = R.mul(want, (abs(k) % 2 if R.binary else abs(k)))
                    z = collapsed(R, Y, m, t)
                    assert z == want, (fld, m, t, k, z, want)
                    if m <= 2:
                        assert literal(R, Y, A) == want
                        brute += 1
                    if R.binary:
                        assert collapsed(R, Y, m, t, True) == want
                    assert (
                        len(set(A)) == n if 0 < t < m - 1 or m == 1 else len(set(A)) < n
                    )
                    count += 1
        print("singleton", fld, "signed checks", count, "literal", brute)
    R = Ring(0)
    e = identity(5)
    vals = set()
    for p in permutations(range(5)):
        vals.add(collapsed(R, pick(e, p), 2, 0, True))
    print("varying T_s, rank 5, permutation inputs", sorted(vals))
    assert len(vals) > 1


if __name__ == "__main__":
    main()
