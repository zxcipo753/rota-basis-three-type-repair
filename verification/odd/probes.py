"""Small raw-placement tests for the rank-three seed and for a private pair."""

import itertools
import random

from gf import GF, placement_det


def check_legal(word, n):
    m = (n - 1) // 2
    assert len(word) == n
    assert all(len(s) == len(set(s)) == m and set(s) <= set(range(n)) for s in word)
    assert [sum(i in s for s in word) for i in range(n)] == [m] * n


def normal(field, x, axes, labels):
    n = len(x)
    unit = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    columns = [unit[i] for i in axes] + [tuple(row[i] for row in x) for i in labels]
    return [field.det(list(map(list, zip(*(columns + [u]))))) for u in unit]


def check_seed():
    f = GF(2)
    x = [[f.exp[(i * j) % 3] for j in range(3)] for i in range(3)]
    axes = [(i,) for i in range(3)]
    check_legal(axes, 3)
    ds = []
    for p in itertools.permutations(range(3)):
        labels = [(i,) for i in p]
        check_legal(labels, 3)
        ds.append(placement_det(f, x, axes, labels))
    assert f.det(x) != 0 and not any(ds)
    print("rank 3 GF(4) Fourier: det =", f.det(x), "all six D =", ds)


def check_pairs():
    rng = random.Random(1701)
    for n in (3, 5, 7, 11):
        m = (n - 1) // 2
        full = set(range(n))
        first = set(range(m))
        # Axis intersection 0 or 1 (available-support intersection 1 or 2).
        for overlap in (0, 1):
            second = set(range(m - overlap, 2 * m - overlap))
            missing = n - 1
            free_axes = full - first - second
            for degree in (1, 2, 4):
                f = GF(degree)
                for singular in (False, True):
                    while True:
                        x = f.rand_matrix(n, rng)
                        if f.det(x):
                            break
                    if singular:
                        x[-1] = x[0][:]
                    sums = [[0] * n for _ in range(n)]
                    for p in itertools.combinations(sorted(full - {missing}), m):
                        q = sorted(full - {missing} - set(p))
                        u = normal(f, x, sorted(first), q)
                        v = normal(f, x, sorted(second), p)
                        for i, j in itertools.combinations(range(n), 2):
                            sums[i][j] ^= f.mul(u[i], v[j]) ^ f.mul(u[j], v[i])
                    for i, j in itertools.combinations(range(n), 2):
                        predicted = 0
                        if not overlap and (i in free_axes or j in free_axes):
                            other = j if i in free_axes else i
                            predicted = f.det(
                                [
                                    [x[h][l] for l in sorted(full - {missing})]
                                    for h in sorted(full - {other})
                                ]
                            )
                        assert sums[i][j] == predicted
        print(
            f"rank {n} private pair: all wedge coordinates matched, support intersections 1,2; GF(2,4,16), invertible/singular",
            flush=True,
        )


if __name__ == "__main__":
    check_seed()
    check_pairs()
