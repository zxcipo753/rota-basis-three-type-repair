"""Check complementary private pairs, including the 3- and 7-column residual formulas."""

from itertools import combinations, product
import random
from balance import Raw, indices, mask, random_matrices, subsets
from probes import GF, check_legal, normal


def hubs(n, p, omitted, order, shift):
    m = n // 2
    h = n - 2 * p
    words = [0] * h
    position = shift
    for i in order:
        for _ in range(m - p + int(i in omitted)):
            j = position % h
            assert not words[j] & (1 << i)
            words[j] |= 1 << i
            position += 1
    return words


def wedge(field, one, two):
    out = {}
    for a, x in one.items():
        for b, y in two.items():
            if not a & b:
                out[a | b] = out.get(a | b, 0) ^ field.mul(x, y)
    return {s: v for s, v in out.items() if v}


def row_as_form(row):
    return {1 << i: v for i, v in enumerate(row) if v}


def check(n, p, field, x, rng):
    full = (1 << n) - 1
    m = n // 2
    h = n - 2 * p
    b = rng.sample(range(n), p)
    a = rng.sample(range(n), p)
    bm, am = mask(b), mask(a)
    ah = hubs(n, p, b, rng.sample(range(n), n), rng.randrange(h))
    lh = hubs(n, p, a, rng.sample(range(n), n), rng.randrange(h))
    axes = []
    label_pairs = []
    raw = Raw(field, x)
    total = {0: 1}
    for i, j in zip(b, a):
        joint = full ^ (1 << i)
        ax = mask(rng.sample(indices(joint), m))
        ay = joint ^ ax
        axes.extend((ax, ay))
        options = []
        local = {}
        for lx in subsets(full ^ (1 << j), m):
            ly = full ^ lx ^ (1 << j)
            options.append((lx, ly))
            u = row_as_form(normal(field, x, indices(ax), indices(lx)))
            v = row_as_form(normal(field, x, indices(ay), indices(ly)))
            for s, value in wedge(field, u, v).items():
                local[s] = local.get(s, 0) ^ value
        total = wedge(field, total, local)
        label_pairs.append(options)
    axes.extend(ah)
    check_legal([indices(s) for s in axes], n)
    for pair_group in label_pairs:
        for xx, yy in pair_group:
            assert not xx & yy and xx.bit_count() == yy.bit_count() == m
    counts = [sum(j in indices(l) for l in lh) + p - int(j in a) for j in range(n)]
    assert counts == [m] * n and all(v.bit_count() == m for v in lh)
    rows = [normal(field, x, indices(aa), indices(ll)) for aa, ll in zip(ah, lh)]
    for row in rows:
        total = wedge(field, total, row_as_form(row))
    left = total.get(full, 0)
    right = 0
    for K in subsets(full ^ bm, h):
        minor = field.det(
            [[x[i][j] for j in indices(full ^ am)] for i in indices(bm | K)]
        )
        residual = field.det([[row[j] for j in indices(K)] for row in rows])
        right ^= field.mul(minor, residual)
    right = field.mul(field.pow(field.det(x), p - 1), right)
    assert left == right
    if n == 5 or (n == 7 and p == 2):
        brute = 0
        for pairs in product(*label_pairs):
            labels = tuple(v for pair in pairs for v in pair) + tuple(lh)
            check_legal([indices(v) for v in labels], n)
            brute ^= raw.value([full ^ v for v in axes], labels)
        assert brute == left
    if h == 1:
        # The sum of all 1+(ij) is the identity on these disjointness coefficients for odd m.
        # Check it at a random permutation without using the exterior representation.
        for _ in range(5):
            perm = rng.sample(range(n), n)
            image = mask(perm[i] for i in a)
            f = int(not (bm & image))
            z = 0
            for i, j in combinations(range(n), 2):
                swap = image
                if ((image >> i) ^ (image >> j)) & 1:
                    swap ^= (1 << i) | (1 << j)
                z ^= f ^ int(not bm & swap)
            assert z == (m % 2) * f


def main():
    rng = random.Random(91411)
    for n, p in ((5, 1), (5, 2), (7, 2), (7, 3), (11, 2), (11, 4), (11, 5)):
        for degree in (1, 2, 4):
            field = GF(degree)
            for x in random_matrices(field, n, rng)[:2]:
                check(n, p, field, x, rng)
        print(
            f"n={n} pairs={p} hubs={n - 2 * p} GF(2,4,16) invertible/singular: matched",
            flush=True,
        )


if __name__ == "__main__":
    main()
