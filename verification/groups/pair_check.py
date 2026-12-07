"""Direct common-hub shuffle, distinct-hub counterexample and compound cofactor."""

from itertools import combinations
from random import Random
from arithmetic import Ring, basis, pick, sign, identity


def split_sum(R, u, v, x, H, H2):
    m = len(u)
    result = 0
    for Q in combinations(range(2 * m), m):
        P = tuple(i for i in range(2 * m) if i not in Q)
        left = R.det(u + pick(x, Q) + H)
        right = R.det(v + pick(x, P) + H2)
        result = R.add(result, R.sign(R.mul(left, right), sign(Q + P)))
    return result


def check():
    rng = Random(539)
    for field in (0, 2, 4, 16, 1000003):
        R = Ring(field)
        count = nonzero = 0
        for m, c in ((1, 2), (2, 2), (3, 2), (4, 2), (3, 3), (2, 3)):
            n = 2 * m + c
            for case in range(5):
                a = basis(R, n, rng)
                x = basis(R, n, rng)
                y = basis(R, n, rng)
                u, v, H = a[:m], a[m : 2 * m], y[:c]
                if case == 0:
                    x = a
                    H = a[2 * m :]
                if case == 1:
                    x = (x[1],) + x[1:]
                if case == 2:
                    H = (H[1],) + H[1:]
                got = split_sum(R, u, v, x[: 2 * m], H, H)
                want = R.mul(R.det(u + v + H), R.det(x[: 2 * m] + H))
                assert got == want, (field, m, c, got, want)
                count += 1
                nonzero += bool(want)
        print("common hub", field, "checks", count, "nonzero", nonzero)
    # In rank 4, with different shared lists the product formula need not hold.
    R = Ring(0)
    e = identity(4)
    u = e[:1]
    v = e[1:2]
    H = (e[1], e[3])
    H2 = (e[0], e[3])
    x = (e[2], e[2])
    # Replace the coordinates by a witness with a nonzero raw alternating sum.
    for i, j in combinations(range(4), 2):
        for k, l in combinations(range(4), 2):
            H = (e[i], e[j])
            H2 = (e[k], e[l])
            for r, s in combinations(range(4), 2):
                x = (e[r], e[s])
                value = split_sum(R, u, v, x, H, H2)
                if value and not R.det(u + v + H):
                    print(
                        "distinct hubs: rank 4, u=0 v=1, X=",
                        (r, s),
                        "H=",
                        (i, j),
                        "H2=",
                        (k, l),
                        "raw",
                        value,
                        "product 0",
                    )
                    return
    raise AssertionError


if __name__ == "__main__":
    check()
