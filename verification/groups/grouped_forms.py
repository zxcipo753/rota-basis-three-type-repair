"""Exterior pair collapse, local signs and global complementary-minor assembly."""

from itertools import combinations
from math import comb
from random import Random
from arithmetic import Ring, basis, identity, minor, sign, power


def comp(n, T):
    return tuple(i for i in range(n) if i not in T)


def form(R, X, A, Q, F):
    if set(A) & set(F):
        return 0
    rows = comp(len(X), A + F)
    return R.sign(minor(R, X, rows, Q), sign(A + rows + F))


def raw(R, X, A, B, alpha, F):
    n = len(X)
    m = len(A)
    c = len(alpha)
    bar = comp(n, alpha)
    result = 0
    for Z in combinations(F, c):
        rem = tuple(j for j in F if j not in Z)
        if set(A) & set(Z) or set(B) & set(rem):
            continue
        for Q in combinations(bar, m):
            P = tuple(j for j in bar if j not in Q)
            z = R.mul(form(R, X, A, Q, Z), form(R, X, B, P, rem))
            result = R.add(
                result, R.sign(z, sign(Q + P + alpha) * sign(Z + rem) * sign(F))
            )
    return result


def axes(r, c):
    n = (2 * r + 1) * c
    m = r * c
    sub = lambda u: tuple(range(u * c, (u + 1) * c))
    Ks = [sub(s) for s in range(r)]
    hub = tuple(range(m, 2 * m))
    Fhub = sub(2 * r)
    pairs = []
    for s, K in enumerate(Ks):
        F = tuple(sorted(Ks[(s + 1) % r] + sub(r + s)))
        rest = comp(n, K + F)
        A = tuple(sorted(K + rest[: m - c]))
        B = tuple(sorted(K + rest[m - c :]))
        pairs.append((K, F, A, B))
    return n, hub, Fhub, pairs


def sign_at_identity(n, K, F, A, B):
    c = len(K)
    Z = F[:c]
    W = F[c:]
    Q = comp(n, A + Z)
    P = comp(n, B + W)
    return sign(Q + P + K) * sign(A + Q + Z) * sign(B + P + W) * sign(Z + W)


def parts(T, c):
    if not T:
        yield ()
        return
    for P in combinations(T, c):
        for ps in parts(tuple(x for x in T if x not in P), c):
            yield (P,) + ps


def assembly(R, X, r, c):
    n, hub, Z, pairs = axes(r, c)
    ids = tuple(range(n))
    m = r * c
    Ks = tuple(z for K, F, A, B in pairs for z in K)
    orient = sign(tuple(q for K, F, A, B in pairs for q in F) + Z)
    unit = orient * sign(hub + Ks + Z)
    coef = comb(2 * c, c) ** r
    for K, F, A, B in pairs:
        unit *= sign_at_identity(n, K, F, A, B)
    # Cofactor sign in row K, column alpha changes by (-1)^(sum(K)+sum(alpha)).
    memo = {}
    for K, F, A, B in pairs:
        for a in combinations(ids, c):
            memo[K, a] = R.sign(
                minor(R, X, comp(n, K), comp(n, a)), (-1) ** (sum(K) + sum(a))
            )
    result = 0
    for L in combinations(ids, m):
        H = minor(R, X, Ks, L)
        if not H:
            continue
        for blocks in parts(L, c):
            word = tuple(i for s in blocks for i in s)
            v = H
            for (K, F, A, B), a in zip(pairs, blocks):
                v = R.mul(v, memo[K, a])
            result = R.add(result, R.sign(v, sign(word)))
    multiplier = coef % 2 if R.binary else coef
    got = R.sign(R.mul(multiplier, result), unit)
    assert result == power(R, R.det(X), r)
    assert got == R.sign(R.mul(multiplier, power(R, R.det(X), r)), unit)
    return got, unit


def main():
    rng = Random(329)
    for field in (0, 2, 4, 16, 1000003):
        R = Ring(field)
        for c in (2, 3):
            # Literal local exterior expansion, including non-overlap and singular inputs.
            r = 2
            n, hub, Z, pairs = axes(r, c)
            K, F, A, B = pairs[0]
            sg = sign_at_identity(n, K, F, A, B)
            X = basis(R, n, rng)
            beta = K if c == 3 else tuple(sorted(rng.sample(range(n), c)))
            for Bmat, bad in (
                (identity(n), False),
                (X, False),
                ((X[1],) + X[1:], False),
                (X, True),
            ):
                test = tuple(sorted((set(F) - {F[0]}) | {K[0]})) if bad else F
                y = raw(R, Bmat, A, B, beta, test)
                coeff = comb(2 * c, c) % 2 if R.binary else comb(2 * c, c)
                want = (
                    0
                    if bad
                    else R.sign(
                        R.mul(coeff, minor(R, Bmat, comp(n, K), comp(n, beta))),
                        sg * (-1) ** (sum(K) + sum(beta)),
                    )
                )
                assert y == want, (field, c, y, want)
        n = 10
        X = basis(R, n, rng)
        for Y in (X, (X[1],) + X[1:]):
            assembly(R, Y, 2, 2)
        print(
            "grouped",
            field,
            "8 literal wedge evaluations; 2 global complementary-minor sums",
            flush=True,
        )


if __name__ == "__main__":
    main()
