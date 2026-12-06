"""Construct last-basis prefixes in odd characteristic via blocks of size two and five."""
import itertools
import json
import random

from asymmetric import block_sizes
from positive_checks import match_rows


def identity(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def reduce_rows(rows, width, p):
    matrix = [list(r) for r in rows]
    pivots = []
    for j in range(width):
        k = len(pivots)
        h = next((i for i in range(k, len(matrix)) if matrix[i][j] % p), None)
        if h is None:
            continue
        matrix[k], matrix[h] = matrix[h], matrix[k]
        matrix[k] = [(v * pow(matrix[k][j], -1, p)) % p for v in matrix[k]]
        for i, row in enumerate(matrix):
            if i != k and row[j]:
                matrix[i] = [(v - row[j] * w) % p for v, w in zip(row, matrix[k])]
        pivots.append(j)
    return matrix, pivots


def independent(vectors, dim, p):
    return len(reduce_rows(vectors, dim, p)[1]) == len(vectors)


def in_coordinates(first, second, p):
    n = len(first)
    augmented, pivots = reduce_rows([x + y for x, y in zip(first, identity(n))], n, p)
    assert len(pivots) == n
    inverse = [row[n:] for row in augmented]
    return [tuple(sum(v[i] * inverse[i][j] for i in range(n)) % p for j in range(n)) for v in second]


def split(vectors, sizes, p):
    remaining = list(range(len(vectors)))
    start = 0
    answer = []
    for size in sizes:
        end = start + size
        for selected in itertools.combinations(remaining, size):
            local = [vectors[j][start:end] for j in selected]
            if not independent(local, size, p):
                continue
            others = [j for j in remaining if j not in selected]
            if independent([vectors[j][end:] for j in others], len(others), p):
                answer.append((selected, local))
                remaining = others
                break
        else:
            raise AssertionError('No partition into projected bases')
        start = end
    return answer


def rank_five_cycle(first, second, p):
    vectors = in_coordinates(first, second, p)
    for tau in itertools.permutations(range(5)):
        product = 1
        for i, j in enumerate(tau):
            product = product * vectors[i][j] % p
        if not product:
            continue
        aligned = [tau.index(j) for j in range(5)]
        for tail in itertools.permutations(range(1, 5)):
            order = (0,) + tail
            pi = {j: order[(i + 1) % 5] for i, j in enumerate(order)}
            alternative = 1
            for j in range(5):
                alternative = alternative * vectors[aligned[j]][pi[j]] % p
            if product == alternative:
                continue
            known = [tuple(first[order[(order.index(j) + power) % 5]] for j in range(5)) for power in (2, 3, 4)]
            return known, [tuple(second[i] for i in aligned)]
    raise AssertionError('Missing cyclic rank-five completion')


def prefix(a, first, b, second, p):
    n = a + b + 1
    if a < b:
        second_rows, first_rows = prefix(b, second, a, first, p)
        return first_rows, second_rows
    if b == 0:
        return [first[i:] + first[:i] for i in range(a)], []
    if (a, b) == (3, 1):
        return rank_five_cycle(first, second, p)
    if b == 1:
        sizes = [5] * (n % 2) + [2] * ((n - 5 * (n % 2)) // 2)
    else:
        sizes = block_sizes(a, b)
    assert sum(sizes) == n
    parts = split(in_coordinates(first, second, p), sizes, p)
    ordinary_cols = []
    known = [[] for _ in range(b)]
    start = 0
    for size, (indices, projected) in zip(sizes, parts):
        end = start + size
        units = identity(size)
        local_a, local_b = prefix(size - b - 1, units, b, tuple(projected), p)
        exterior = first[:start] + first[end:]
        for j in range(size):
            ordinary_cols.append(set(exterior) | {first[start + r[j].index(1)] for r in local_a})
        back = {q: second[i] for q, i in zip(projected, indices)}
        for row, local in zip(known, local_b):
            row.extend(back[v] for v in local)
        start = end
    return match_rows(ordinary_cols, first, a), list(map(tuple, known))


def column_normal(col, n, p):
    reduced, pivots = reduce_rows(col, n, p)
    assert len(pivots) == n - 1
    free, = set(range(n)) - set(pivots)
    h = [0] * n
    h[free] = 1
    for i, j in enumerate(pivots):
        h[j] = -reduced[i][free] % p
    assert all(sum(x * y for x, y in zip(v, h)) % p == 0 for v in col)
    return h


def check():
    rng = random.Random(1720261206)
    summary = {}
    for p in (3, 5, 7):
        counts = 0
        for a, b in ((3, 1), (5, 1), (3, 2), (5, 2), (7, 3), (8, 5), (9, 4), (4, 9)):
            n = a + b + 1
            first = identity(n)
            for changes in (0, 4 * n):
                second = list(first)
                for _ in range(changes):
                    i, j = rng.sample(range(n), 2)
                    k = rng.randrange(1, p)
                    second[i] = tuple((x + k * y) % p for x, y in zip(second[i], second[j]))
                rng.shuffle(second)
                rows_a, rows_b = prefix(a, first, b, tuple(second), p)
                assert len(rows_a) == a and len(rows_b) == b
                assert all(set(r) == set(first) for r in rows_a)
                assert all(set(r) == set(second) for r in rows_b)
                normals = [column_normal(col, n, p) for col in zip(*rows_a, *rows_b)]
                assert independent(normals, n, p)
                counts += 1
        summary[p] = counts
    return dict(verified_prefixes=summary, maximum_rank=14)


if __name__ == '__main__':
    print(json.dumps(check(), indent=2))
