"""Exact coefficients by enumerating local perfect matchings and multiplying their weights."""
from collections import Counter
from functools import reduce
from math import prod
from operator import and_, or_


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def sign(order):
    return (-1) ** sum(x > y for i, x in enumerate(order) for y in order[i + 1:])


def matchings(groups, neighbors):
    """List row assignments in group order, visiting the sparsest columns first."""
    order = sorted(groups, key=lambda g: neighbors[g].bit_count())
    assignment = {}
    def visit(i, occupied):
        if i == len(order):
            yield tuple(assignment[g] for g in groups)
            return
        g = order[i]
        for row in bits(neighbors[g] & ~occupied):
            assignment[g] = row
            yield from visit(i + 1, occupied | 1 << row)
    yield from visit(0, 0)


def local_factors(rows, columns, left):
    neighbors = [rows & col for col in columns]
    groups = list(range(len(columns)))
    allowed = [0] * len(groups)
    for assignment in matchings(groups, neighbors):
        for g, row in enumerate(assignment):
            allowed[g] |= 1 << row
    if not all(allowed):
        return 0, []
    # Unused edges have zero contribution. Connected components of the
    # remaining bipartite graph therefore factor the signed polynomial.
    remaining = set(groups)
    group_order, row_order, factors = [], [], []
    while remaining:
        block = {min(remaining)}
        while True:
            rows_used = reduce(or_, (allowed[g] for g in block))
            larger = {g for g in remaining if allowed[g] & rows_used}
            if larger == block:
                break
            block = larger
        remaining -= block
        ordered = sorted(block)
        group_order.extend(ordered)
        row_order.extend(bits(rows_used))
        terms = Counter()
        for assignment in matchings(ordered, allowed):
            mask = sum(1 << r for g, r in zip(ordered, assignment) if g < left)
            terms[mask] += sign(assignment)
        factors.append({m: v for m, v in terms.items() if v})
    return sign(group_order) * sign(row_order), factors


def multiply(factors, target):
    """Strip compulsory monomials and close each exponent as its last factor passes."""
    n = len(target)
    variable = []
    scalar = 1
    for factor in factors:
        if not factor:
            return 0
        common = reduce(and_, factor)
        for j in bits(common):
            target[j] -= 1
        if len(factor) == 1:
            scalar *= factor[common]
        else:
            variable.append({m ^ common: v for m, v in factor.items()})
    if min(target) < 0:
        return 0
    if not variable:
        return scalar if not any(target) else 0
    supports = [reduce(or_, f) for f in variable]
    counts = [sum((mask >> j) & 1 for mask in supports) for j in range(n)]
    if any(t > c for t, c in zip(target, counts)):
        return 0
    # A carry-free packed exponent vector. The guard bit in each digit
    # implements all coordinate upper and lower bounds simultaneously.
    width = (2 * max(counts) + 1).bit_length() + 1
    unit = [1 << (width * j) for j in range(n)]
    guard = sum(unit) << (width - 1)
    def encode(values):
        return sum(u * v for u, v in zip(unit, values))
    used = [0] * n
    rest = set(range(len(variable)))
    states = {0: scalar}
    upper = guard + encode(target)
    while rest:
        def cost(i):
            after = [v + ((supports[i] >> j) & 1) for j, v in enumerate(used)]
            size = prod(1 + min(seen, count-seen, t, count-t)
                        for seen, count, t in zip(after, counts, target))
            return size, len(variable[i]), i
        i = min(rest, key=cost)
        rest.remove(i)
        for j in bits(supports[i]):
            used[j] += 1
        lower = guard - encode([max(0, t - count + seen)
                                for t, count, seen in zip(target, counts, used)])
        result = {}
        for mask, coefficient in variable[i].items():
            step = sum(unit[j] for j in bits(mask))
            for old, v in states.items():
                key = old + step
                if (upper - key) & (lower + key) & guard == guard:
                    if len(result) >= 10000 and key not in result:
                        raise MemoryError('Coefficient frontier exceeds the certificate replay limit')
                    result[key] = result.get(key, 0) + v * coefficient
        states = {k: v for k, v in result.items() if v}
    return states.get(encode(target), 0)


def coefficient(record):
    a, b, c = record['typ']
    n = a + b + c
    factors = []
    scalar = 1
    for row in record['rows']:
        local_sign, pieces = local_factors(row, record['columns'], b)
        if not local_sign:
            return 0
        scalar *= local_sign
        factors.extend(pieces)
    return scalar * multiply(factors, [b] * n)
