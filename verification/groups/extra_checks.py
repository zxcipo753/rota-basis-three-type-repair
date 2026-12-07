"""Literal compound minors and small ordinary inputs, including equal and unequal bases."""

from itertools import combinations
from random import Random
from arithmetic import Ring, basis, identity, minor, sign
from weighted import linear, row_factor, check
from matroid_bundles import partition
from grouped_forms import comp, form


def elementary(R, m, c, rng):
    n = 2 * m + c
    A = tuple(range(m))
    B = tuple(range(m, 2 * m))
    meet = tuple(range(2 * m, n))
    X = basis(R, n, rng)
    alpha = tuple(sorted(rng.sample(range(n), c)))
    target = tuple(sorted(rng.sample(range(2 * m), c)))
    # Two disjoint lists of c insertions, covering all repeated rows.
    perA = tuple(x for x in target if x in B)
    perB = tuple(x for x in target if x in A)
    Z = tuple(sorted(perA + meet[: len(perB)]))
    W = tuple(sorted(perB + meet[len(perB) :]))
    for Y, ZZ, WW in (
        (X, Z, W),
        ((X[1],) + X[1:], Z, W),
        (X, tuple(B[:c]), tuple(A[:c])),
    ):
        rr = comp(n, A + ZZ)
        ss = comp(n, B + WW)
        bar = comp(n, alpha)
        total = 0
        for Q in combinations(bar, m):
            P = tuple(t for t in bar if t not in Q)
            v = R.mul(form(R, Y, A, Q, ZZ), form(R, Y, B, P, WW))
            total = R.add(total, R.sign(v, sign(Q + P)))
        expected = R.sign(
            minor(R, Y, rr + ss, bar), sign(A + rr + ZZ) * sign(B + ss + WW)
        )
        assert expected == total


def triple333(R, rng):
    n = 9
    A = identity(n)
    B = basis(R, n, rng)
    C = basis(R, n, rng)
    ind = linear(R, A + B + C)
    for _ in range(200):
        labels = list(range(n))
        rng.shuffle(labels)
        axes = [list(labels[(i + j) % n] for j in range(3)) for i in range(n)]
        tokens = [(j, h) for j in range(n, 2 * n) for h in range(3)]
        rng.shuffle(tokens)
        ys = partition(tokens, axes, lambda z: len(z) <= 6 and ind(z))
        prefix = [a + y for a, y in zip(axes, ys)]
        try:
            last = partition(
                [(j, h) for j in range(2 * n, 3 * n) for h in range(3)], prefix, ind
            )
        except AssertionError:
            continue
        assert all(ind(tuple(x + y)) and len(x + y) == 9 for x, y in zip(prefix, last))
        for arr in (axes, ys, last):
            row_factor(arr, 3)
        return
    raise AssertionError("no witness")


if __name__ == "__main__":
    rng = Random(4271)
    for fld in (0, 2, 4, 16, 1000003):
        R = Ring(fld)
        for m, c in ((2, 2), (3, 2), (4, 2), (3, 3)):
            elementary(R, m, c, rng)
        for a, b, c, mode in (
            (4, 2, 3, "three"),
            (1, 2, 3, (1, 1)),
            (3, 3, 2, (1, 1)),
            (4, 4, 2, (1, 1)),
        ):
            n = a + b + c
            check(
                a,
                b,
                c,
                linear(R, identity(n) + basis(R, n, rng) + basis(R, n, rng)),
                mode,
            )
        triple333(R, rng)
        print("compound pair", fld, "12 checks; 5 ordinary physical arrays")
