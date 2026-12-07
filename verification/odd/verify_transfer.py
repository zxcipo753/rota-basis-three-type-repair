"""Independent dense unbalanced determinants and sparse, fully balanced rank-eleven checks."""

from random import Random
import resource
import sys
from balance import (
    Raw,
    check_legal,
    degree,
    indices,
    mask,
    odd_shape,
    random_matrices,
    seed_inputs,
    split_rows,
    star,
    subsets,
)
from probes import GF, normal


def masked(x, p, f):
    n = len(x)
    return [
        [
            x[i][a]
            if all(not (z & (1 << a)) or t & (1 << i) for t, z in zip(p, f))
            else 0
            for a in range(n)
        ]
        for i in range(n)
    ]


def unequal_raw(field, x, p, f):
    n = len(x)
    k = (n + 1) // 2
    full = (1 << n) - 1
    out = (full,) * (k - 1) + p
    labels = seed_inputs(f)
    return field.det(
        [normal(field, x, indices(full ^ s), indices(z)) for s, z in zip(out, labels)]
    )


def from_seed(labels, f):
    k = len(f)
    src = seed_inputs(f)
    received = src[k - 1]
    for j in range(k - 1):
        if labels[j] & ~src[j] or f[j + 1] & ~labels[k + j]:
            return False
        moved = src[j] ^ labels[j]
        to_leaf = labels[k + j] ^ f[j + 1]
        if to_leaf & ~moved:
            return False
        to_center = moved ^ to_leaf
        if to_center.bit_count() != f[j + 1].bit_count() or to_center & received:
            return False
        received |= to_center
    return received == labels[k - 1]


def sparse_raw(field, x, p, f, block):
    """Enumerate all candidate nonzero raw placements for a two-by-two diagonal block.

    A determinant with any nonzero term uses distinct final missing axes. Outside
    the given block, each minor forces exactly the same row and label bit.
    """
    n, k = len(x), len(p)
    full = (1 << n) - 1
    b = mask(block)
    out, src = star(p), seed_inputs(f)
    raw = Raw(field, x)
    opts = []
    for j, s in enumerate(out):
        candidates = []
        for i in indices(s):
            t = s ^ (1 << i)
            for small in subsets(b, (t & b).bit_count()):
                lab = (t & ~b) | small
                if j < k - 1 and lab & ~src[j]:
                    continue
                if j >= k - 1 and src[j] & ~lab:
                    continue
                key = s, lab
                if key not in raw.rows:
                    raw.rows[key] = normal(field, x, indices(full ^ s), indices(lab))
                if raw.rows[key][i]:
                    candidates.append((1 << i, lab))
        opts.append(candidates)
    order = sorted(range(n), key=lambda j: len(opts[j]))
    labels = [0] * n
    supported = set()

    def search(pos, used):
        if pos == n:
            if from_seed(labels, f):
                supported.add(tuple(labels))
            return
        j = order[pos]
        for bit, lab in opts[j]:
            if used & bit:
                continue
            labels[j] = lab
            search(pos + 1, used | bit)

    search(0, 0)
    val = 0
    for lab in supported:
        check_legal([indices(z) for z in lab], n)
        val ^= raw.value(out, lab)
    return val, len(supported)


def main():
    rng = Random(14031)
    for k in range(3, 81):
        s = odd_shape(k)
        assert sum(s) == 2 * k - 1 and min(s) > 0 and len(s) == k and degree(s) % 2
    print("odd hook dimensions independently checked for 3 <= k <= 80")
    for n in (5, 7, 11, 15):
        k = (n + 1) // 2
        s = odd_shape(k)
        for d in (1, 2, 4):
            field = GF(d)
            for x in random_matrices(field, n, rng):
                for trial in range(4):
                    order = list(range(n))
                    rng.shuffle(order)
                    p = split_rows(s, order)
                    if trial % 2:
                        rng.shuffle(order)
                    q = split_rows(s, order)
                    f = tuple(z ^ (1 << rng.choice(indices(z))) for z in q)
                    star(p)
                    pred = field.mul(
                        field.pow(field.det(x), k - 2), field.det(masked(x, p, f))
                    )
                    assert unequal_raw(field, x, p, f) == pred
        print(
            f"n={n} {s}, dimension {degree(s)}: 36 dense raw unequal-size brackets, GF(2,4,16), invertible/singular"
        )
    n = 11
    k = 6
    p = split_rows(odd_shape(k))
    f = tuple(z ^ (z & -z) for z in p)
    a, b = indices(f[0])[0], indices(f[1])[0]
    for d in (1, 2, 4):
        field = GF(d)
        special = 1 if d == 1 else field.exp[1]
        cases = (((special, 0), (0, 1)), ((1, 1), (1, 0)), ((1, 1), (1, 1)))
        results = []
        for block in cases:
            x = [[int(i == j) for j in range(n)] for i in range(n)]
            for row, i in enumerate((a, b)):
                for col, j in enumerate((a, b)):
                    x[i][j] = block[row][col]
            actual, count = sparse_raw(field, x, p, f, (a, b))
            pred = field.mul(field.pow(field.det(x), k - 2), field.det(masked(x, p, f)))
            assert actual == pred == unequal_raw(field, x, p, f)
            results.append((actual, count))
        print(
            f"n=11 GF({field.q}) complete balanced seed sum (value,candidate layouts) {results}",
            flush=True,
        )
    mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (
        1024**2 if sys.platform == "darwin" else 1024
    )
    assert mb < 512
    print(f"peak RSS {mb:.1f} MiB")


if __name__ == "__main__":
    main()
