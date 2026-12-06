"""Check the unequal-multiplicity induction and construct binary late-basis prefixes."""
import itertools
import json
import math
import random
from functools import lru_cache

from dynamic import binary_rank
from positive_checks import match_rows


def block_sizes(a, b):
    n = a + b + 1
    assert a > b >= 1
    if b == 1:
        return [3] * (n % 2) + [2] * ((n - 3 * (n % 2)) // 2)
    blocks, remainder = divmod(n, b + 1)
    sizes = [b + 1] * blocks
    if remainder == b:
        sizes[0] += 1
        sizes[1] += b - 1
    else:
        sizes[0] += remainder
    return sizes


@lru_cache(None)
def verify_reduction(a, b):
    sizes = block_sizes(a, b)
    assert len(sizes) >= 2 and sum(sizes) == a + b + 1
    for size in sizes:
        local = size - b - 1
        if b == 1:
            assert local in (0, 1)
        else:
            assert 0 <= local < b
            if local:
                verify_reduction(b, local)


def coordinates(basis, points):
    pivots = {}
    for i, vector in enumerate(basis):
        mask = 1 << i
        while vector:
            p = vector.bit_length() - 1
            if p not in pivots:
                pivots[p] = (vector, mask)
                break
            x, y = pivots[p]
            vector ^= x
            mask ^= y
        else:
            raise ValueError('Dependent reference basis')
    answer = []
    for vector in points:
        mask = 0
        while vector:
            x, y = pivots[vector.bit_length() - 1]
            vector ^= x
            mask ^= y
        answer.append(mask)
    return answer


def partition_basis(vectors, sizes):
    # Laplace expansion gives a nonsingular minor whose complementary minor is nonsingular.
    remaining = list(range(len(vectors)))
    start = 0
    blocks = []
    for size in sizes:
        end = start + size
        mask = (1 << size) - 1
        for selected in itertools.combinations(remaining, size):
            others = [j for j in remaining if j not in selected]
            local = [(vectors[j] >> start) & mask for j in selected]
            if binary_rank(local) == size and binary_rank([vectors[j] >> end for j in others]) == len(others):
                blocks.append((selected, local))
                remaining = others
                break
        else:
            raise AssertionError('No complementary nonsingular minors')
        start = end
    return blocks


def normal(vectors, n):
    pivots = {}
    for x in vectors:
        while x:
            p = x.bit_length() - 1
            if p not in pivots:
                pivots[p] = x
                break
            x ^= pivots[p]
    if len(pivots) != n - 1:
        return 0
    free, = set(range(n)) - pivots.keys()
    result = 1 << free
    for p in sorted(pivots):
        if (result & pivots[p]).bit_count() % 2:
            result |= 1 << p
    assert all((x & result).bit_count() % 2 == 0 for x in vectors)
    return result


def prefix(a, first, b, second):
    n = a + b + 1
    assert len(first) == len(second) == n
    if a < b:
        rows_b, rows_a = prefix(b, second, a, first)
        return rows_a, rows_b
    if b == 0:
        return [first[i:] + first[:i] for i in range(a)], []
    if a == b == 1:
        for order in itertools.permutations(second):
            if binary_rank([normal(col, 3) for col in zip(first, order)]) == 3:
                return [first], [order]
        raise AssertionError('Missing binary rank-three prefix')
    sizes = block_sizes(a, b)
    split = partition_basis(coordinates(first, second), sizes)
    majority_sets = []
    minority_rows = [[] for _ in range(b)]
    start = 0
    for size, (indices, local_second) in zip(sizes, split):
        end = start + size
        local_first = tuple(1 << i for i in range(size))
        local_a, local_b = prefix(size - b - 1, local_first, b, tuple(local_second))
        to_parent_b = {v: second[j] for v, j in zip(local_second, indices)}
        exterior = set(first[:start] + first[end:])
        for j in range(size):
            majority_sets.append(exterior | {first[start + r[j].bit_length() - 1] for r in local_a})
        for row, local in zip(minority_rows, local_b):
            row.extend(to_parent_b[x] for x in local)
        start = end
    return match_rows(majority_sets, first, a), [tuple(r) for r in minority_rows]


def check():
    count = 0
    for a in range(2, 251):
        for b in range(1, a):
            verify_reduction(a, b)
            count += 1
    large_cases = 0
    for b in range(2, 26):
        for c in range(1, b):
            t = b + c
            for n in range(t * (t - 1), t * (t - 1) + 2 * t):
                q, r = divmod(n, t)
                assert q >= r and (q - r) * t + r * (t + 1) == n
                if r:
                    verify_reduction(b, c)
                large_cases += 1
    rng = random.Random(20261206)
    cases = []
    for a, b in ((2, 1), (5, 1), (3, 2), (5, 2), (7, 3), (8, 5), (9, 4), (7, 6), (4, 9)):
        n = a + b + 1
        first = tuple(1 << i for i in range(n))
        for changes in (0, n // 2, n, 3 * n):
            second = list(first)
            for _ in range(changes):
                i, j = rng.sample(range(n), 2)
                second[i] ^= second[j]
            rng.shuffle(second)
            assert binary_rank(second) == n
            rows_a, rows_b = prefix(a, first, b, tuple(second))
            assert len(rows_a) == a and len(rows_b) == b
            assert all(sorted(r) == sorted(first) for r in rows_a)
            assert all(sorted(r) == sorted(second) for r in rows_b)
            normals = [normal(col, n) for col in zip(*rows_a, *rows_b)]
            assert binary_rank(normals) == n
        cases.append(dict(a=a, b=b, rank=n, shifted_gcd=math.gcd(a + 1, b + 1), prefixes=4))
    return dict(unequal_pairs=count, consecutive_block_cases=large_cases, binary_prefixes=sum(t['prefixes'] for t in cases), checked=cases)


if __name__ == '__main__':
    print(json.dumps(check(), indent=2))
