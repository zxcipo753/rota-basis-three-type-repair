"""L1 repair for n-1 copies of one basis and one arbitrary basis.

The array is row-major. Ordinary entries are indices in 'base', exceptional
entries are indices in 'extra'. The exceptional row is last. Rank receives
a list of actual host elements, so occurrences in different rows may agree.
Run this file without arguments for the finite checks reported in the note.
"""

from collections import Counter, deque
from itertools import permutations, product
import json


def ranks_of(array, base, extra, rank):
    return [rank([base[i] for i in col[:-1]] + [extra[col[-1]]]) for col in zip(*array)]


def matching(allowed):
    owner = {}

    def place(element, seen):
        for col in allowed[element]:
            if col in seen:
                continue
            seen.add(col)
            if col not in owner or place(owner[col], seen):
                owner[col] = element
                return True
        return False

    for element in range(len(allowed)):
        if not place(element, set()):
            raise ValueError("the row-to-column graph has no perfect matching")
    return owner


def repair(start, base, extra, rank):
    n = len(base)
    array = list(map(list, start))
    rs = ranks_of(array, base, extra, rank)
    assert n * n - sum(rs) == 1
    beta = rs.index(n-1)
    steps = []

    def swap(row, a, b, phase):
        array[row][a], array[row][b] = array[row][b], array[row][a]
        rs = ranks_of(array, base, extra, rank)
        assert all(rs[c] == n for c in range(n) if c != b)
        assert rs[b] >= n-1
        steps.append((phase, row, a, b))
        return rs

    counts = [Counter(col[:-1]) for col in zip(*array)]
    duplicates = [i for i, count in counts[beta].items() if count > 1]
    if duplicates:
        (p,) = duplicates
        kept = [base[i] for i in counts[beta]] + [extra[array[-1][beta]]]
        assert len(kept) == n-1 and rank(kept) == n-1
        t = next(i for i in range(n) if i not in counts[beta] and rank(kept + [base[i]]) == n)
        adj = [[] for _ in range(n)]
        for row, current in enumerate(array[:-1]):
            adj[current.index(p)].append((current.index(t), row))
        parent = {beta: None}
        queue = deque([beta])
        while queue:
            a = queue.popleft()
            if counts[a][p] == 0:
                break
            for b, row in adj[a]:
                if b not in parent:
                    parent[b] = (a, row)
                    queue.append(b)
        assert counts[a][p] == 0
        path = []
        while a != beta:
            previous, row = parent[a]
            path.append((row, previous, a))
            a = previous
        assert len(path) <= (n-1)//2
        for row, a, b in reversed(path):
            rs = swap(row, a, b, "ordinary")

    if min(rs) < n:
        partials = [[base[i] for i in col[:-1]] for col in zip(*array)]
        assert all(len(set(col)) == n-1 for col in partials)
        allowed = [[c for c in range(n) if rank(partials[c] + [y]) == n] for y in extra]
        target = matching(allowed)
        start_last = len(steps)
        while min(rs) < n:
            bad = rs.index(n-1)
            donor = array[-1].index(target[bad])
            assert donor != bad
            rs = swap(n-1, bad, donor, "exceptional")
        assert len(steps) - start_last <= n-1
    assert min(rs) == n
    return steps


def finite_checks():
    from replay import binary_rank, graphic_rank

    def edge(a, b):
        return (1 << (a-1) if a else 0) ^ (1 << (b-1) if b else 0)

    cases = [
        ("K4", [edge(0,1), edge(1,2), edge(2,3)], [edge(0,2), edge(0,3), edge(1,3)], graphic_rank),
        ("K5", [edge(i,i+1) for i in range(4)], [edge(0,2), edge(0,3), edge(0,4), edge(1,3)], graphic_rank),
        ("binary_rank_4", [1,2,4,8], [3,6,12,11], binary_rank),
    ]
    for label, base, extra, rank_fn in cases:
        n = len(base)
        rank = lambda xs: rank_fn(xs, n)
        assert rank(base) == rank(extra) == n and set(base).isdisjoint(extra)
        hist = Counter()
        phases = Counter()
        hard = None
        examined = 0
        for ordinary in product(permutations(range(n)), repeat=n-1):
            array = ordinary + (tuple(range(n)),)
            examined += 1
            if n*n - sum(ranks_of(array, base, extra, rank)) != 1:
                continue
            steps = repair(array, base, extra, rank)
            hist[len(steps)] += 1
            phases[tuple(sorted({s[0] for s in steps}))] += 1
            if hard is None or len(steps) > len(hard["steps"]):
                hard = dict(start=array, steps=steps)
        yield dict(case=label, base=base, extra=extra, quotient_arrangements=examined,
                   defect_one=sum(hist.values()), swaps_to_zero=hist,
                   phases={"+".join(k): v for k,v in phases.items()}, example=hard)


if __name__ == "__main__":
    print(json.dumps(list(finite_checks()), indent=2))
