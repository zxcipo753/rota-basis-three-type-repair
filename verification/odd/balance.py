"""Tabloids, the column transfer, and raw legal placement evaluation in characteristic two."""

from itertools import combinations, permutations
from math import factorial, prod
from probes import check_legal, normal


def indices(mask):
    return tuple(i for i in range(mask.bit_length()) if mask & (1 << i))


def mask(elements):
    return sum(1 << i for i in elements)


def subsets(bits, size):
    return (mask(s) for s in combinations(indices(bits), size))


def odd_shape(k):
    n = 2 * k - 1
    big = 1 << (n.bit_length() - 1)
    d = n - big
    mu = ([d] + [0] * (k - 1)) if big == k else ([1] * d + [0] * (k - d))
    beads = {part + k - 1 - i for i, part in enumerate(mu)}
    assert 0 in beads and big not in beads
    beads.remove(0)
    beads.add(big)
    return tuple(x - k + 1 + i for i, x in enumerate(sorted(beads, reverse=True)))


def degree(shape):
    hooks = (
        part - j + sum(row > j for row in shape[i + 1 :])
        for i, part in enumerate(shape)
        for j in range(part)
    )
    return factorial(sum(shape)) // prod(hooks)


def split_rows(shape, order=None):
    n = sum(shape)
    order = tuple(range(n)) if order is None else order
    result = []
    start = 0
    for size in shape:
        result.append(mask(order[start : start + size]))
        start += size
    return tuple(result)


def star(target):
    """Balanced output word for reading just this tabloid. Masks are output supports."""
    k = len(target)
    n = 2 * k - 1
    full = (1 << n) - 1
    s = tuple(x.bit_count() for x in target)
    extra = [p & -p for p in target[1 : 1 + k - s[0]]]
    center = target[0] | sum(extra)
    leaves = []
    donors = []
    pos = 0
    for j, p in enumerate(target[1:]):
        marker = extra[j] if j < len(extra) else target[0] & -target[0]
        leaf = (full ^ center) | marker
        to_leaf = leaf ^ p
        to_center = sum(extra[pos : pos + s[j + 1] - 1])
        pos += s[j + 1] - 1
        assert p & ~leaf == 0 and to_leaf & to_center == 0
        donors.append(full ^ (to_leaf | to_center))
        leaves.append(leaf)
    assert pos == len(extra)
    result = tuple(donors + [center] + leaves)
    check_legal([indices(full ^ x) for x in result], n)
    return result


def seed_inputs(partial):
    """Sorted holes give one preimage of the first-column polytabloid sum."""
    k = len(partial)
    full = (1 << (2 * k - 1)) - 1
    holes = sum(partial)
    assert sum(x.bit_count() for x in partial) == holes.bit_count() == k - 1
    return tuple(full ^ (1 << h) for h in indices(holes)) + tuple(partial)


def transferred(word, shape):
    """Enumerate the indicated coefficient of the column substitutions over F2."""
    k = len(shape)
    donors = [0] * (k - 1)
    leaves = [0] * (k - 1)

    def visit(j, center):
        if j == k - 1:
            yield tuple(donors + [center] + leaves)
            return
        src, leaf = word[j], word[k + j]
        for tc in subsets(src & ~center, shape[j + 1] - 1):
            for tl in subsets(src & ~tc & ~leaf, k - shape[j + 1]):
                donors[j] = src ^ tc ^ tl
                leaves[j] = leaf | tl
                yield from visit(j + 1, center | tc)

    yield from visit(0, word[k - 1])


class Raw:
    """Cache only n by n definitional brackets, then take the outer determinant."""

    def __init__(self, field, x):
        self.field = field
        self.x = x
        self.n = len(x)
        self.full = (1 << self.n) - 1
        self.rows = {}

    def value(self, output, labels):
        mat = []
        for s, lab in zip(output, labels):
            key = (s, lab)
            if key not in self.rows:
                self.rows[key] = normal(
                    self.field, self.x, indices(self.full ^ s), indices(lab)
                )
            mat.append(self.rows[key])
        return self.field.det(mat)


def toggle(s, x):
    if x in s:
        s.remove(x)
    else:
        s.add(x)


def tabloids(shape):
    n = sum(shape)

    def rec(rest, i):
        if i == len(shape) - 1:
            yield (rest,)
            return
        for x in subsets(rest, shape[i]):
            for other in rec(rest ^ x, i + 1):
                yield (x,) + other

    return list(rec((1 << n) - 1, 0))


def polytabloid_seeds(tab):
    """Permute every Young column except the first, recorded by its old filled boxes."""
    k = len(tab)
    slots = [indices(row) for row in tab]
    old = [0] * k

    def rec(col):
        if col == len(slots[0]):
            yield tuple(old)
            return
        active = [i for i in range(k) if len(slots[i]) > col]
        entries = [1 << slots[i][col] for i in active]
        for assignment in permutations(entries):
            for row, b in zip(active, assignment):
                old[row] ^= b
            yield from rec(col + 1)
            for row, b in zip(active, assignment):
                old[row] ^= b

    yield from rec(1)


def extends(tab, seed):
    return all(a & b == b for a, b in zip(tab, seed))


def random_matrices(field, n, rng):
    exponent = (n - 1) // 2
    while True:
        x = field.rand_matrix(n, rng)
        determinant = field.det(x)
        if determinant and (
            exponent % (field.q - 1) == 0 or field.pow(determinant, exponent) != 1
        ):
            break
    y = [r[:] for r in x]
    y[-1] = y[0][:]
    z = [r[:] for r in x]
    for row in z:
        row[-1] = row[0]
    return x, y, z
