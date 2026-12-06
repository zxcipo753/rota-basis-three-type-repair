"""A second exact expansion, using complementary minors of the whole neighbourhood."""
from functools import cache, lru_cache
from itertools import combinations


def polynomials(record):
    a, b, c = record['typ']
    n = a + b + c
    columns = record['columns']
    left = (1 << b) - 1
    right = ((1 << c) - 1) << b

    @cache
    def minor(rows, groups):
        if not groups:
            return 1
        # Expand on a sparsest column. Its position and the position of
        # each pivot row are measured in the increasing minor orders.
        g = min((i for i in range(b+c) if groups >> i & 1),
                key=lambda i: (rows & columns[i]).bit_count())
        available = rows & columns[g]
        col_position = (groups & ((1 << g)-1)).bit_count()
        result = 0
        while available:
            bit = available & -available
            available -= bit
            parity = (rows & (bit-1)).bit_count() + col_position
            term = minor(rows ^ bit, groups ^ (1 << g))
            result += -term if parity % 2 else term
        return result

    factors = []
    for rows in record['rows']:
        indices = [r for r in range(n) if rows >> r & 1]
        terms = {}
        for pos in combinations(range(b+c), b):
            chosen = sum(1 << indices[j] for j in pos)
            value = minor(chosen, left)
            if value:
                value *= minor(rows ^ chosen, right)
            if value:
                parity = sum(pos) - b * (b-1) // 2
                terms[chosen] = -value if parity % 2 else value
        factors.append(terms)
    minor.cache_clear()
    return factors


def separate(terms):
    """Split a local polynomial when a small coordinate flattening has rank one."""
    from functools import reduce
    from math import gcd
    from operator import and_, or_

    common = reduce(and_, terms)
    if common:
        yield {common: 1}
        terms = {m ^ common: v for m, v in terms.items()}
    variables = reduce(or_, terms)
    indices = [i for i in range(variables.bit_length()) if variables >> i & 1]
    for k in range(2, min(len(indices)//2, 4)+1):
        for chunk in combinations(indices, k):
            mask = sum(1 << i for i in chunk)
            first = {m & mask for m in terms}
            second = {m & ~mask for m in terms}
            if len(first)*len(second) != len(terms):
                continue
            i, j = min(first), min(second)
            line = {u: terms[u | j] for u in first}
            divisor = gcd(*line.values())
            line = {u: v // divisor for u, v in line.items()}
            if any(terms[i | v] % line[i] for v in second):
                continue
            other = {v: terms[i | v] // line[i] for v in second}
            if all(terms[m] == line[m & mask]*other[m & ~mask] for m in terms):
                yield from separate(line)
                yield from separate(other)
                return
    yield terms


def coefficient(record, modulus=None):
    """Contract the coefficient from the desired exponents back to the constant."""
    from functools import reduce
    from operator import or_

    a, b, c = record['typ']
    n = a+b+c
    goal = [b] * n
    factors = []
    scalar = 1
    for table in reversed(polynomials(record)):
        if not table:
            return 0
        for f in separate(table):
            if modulus:
                f = {m: v % modulus for m,v in f.items() if v % modulus}
                if not f:
                    return 0
            if len(f) == 1:
                (m, v), = f.items()
                scalar *= v
                for j in range(n):
                    goal[j] -= (m >> j) & 1
            else:
                factors.append(f)
    if min(goal) < 0:
        return 0
    # Each variable is live from its first factor to its last. Sort factors
    # greedily to keep the number of live coordinates small in the recursion.
    choices = [(f, {j for j in range(n) if reduce(or_, f) >> j & 1}) for f in factors]
    remaining = [sum(j in supp for f, supp in choices) for j in range(n)]
    degrees = remaining.copy()
    ordered = []
    while choices:
        def boundary(i):
            f, supp = choices[i]
            width = 1
            for j, degree in enumerate(degrees):
                after = remaining[j] - int(j in supp)
                width *= 1 + min(after, degree-after, max(0,goal[j]), max(0,degree-goal[j]))
            return width, len(f), i
        i = min(range(len(choices)), key=boundary)
        f, supp = choices.pop(i)
        packed_terms = [(m, tuple(j for j in supp if m >> j & 1), v) for m,v in f.items()]
        ordered.append((packed_terms, {j:remaining[j] for j in supp}))
        for j in supp:
            remaining[j] -= 1

    @lru_cache(maxsize=160000)
    def descend(i, needed):
        if i == len(ordered):
            return int(not any(needed))
        terms, bounds = ordered[i]
        required = sum(1 << j for j,count in bounds.items() if needed[j]==count)
        forbidden = sum(1 << j for j in bounds if needed[j]==0)
        total = 0
        for mask, variables, v in terms:
            if mask & forbidden or required & ~mask:
                continue
            after = bytearray(needed)
            for j in variables:
                after[j] -= 1
            total += v * descend(i+1, bytes(after))
        return total % modulus if modulus else total

    result = scalar * descend(0, bytes(goal))
    descend.cache_clear()
    return result % modulus if modulus else result
