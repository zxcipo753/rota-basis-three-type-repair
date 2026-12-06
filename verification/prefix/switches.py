"""Check the protected majority switch. Only the Python standard library is needed."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
import json
import random


def rank(vectors):
    pivots = {}
    for v in vectors:
        while v and v.bit_length() in pivots:
            v ^= pivots[v.bit_length()]
        if v:
            pivots[v.bit_length()] = v
    return len(pivots)


def double_graphs(n):
    """Give the least unsaturated vertex all its remaining incident edges."""
    degrees = [2] * n
    edges = []

    def rec():
        i = next((v for v in range(n) if degrees[v]), n)
        if i == n:
            yield tuple(edges)
            return
        needed = degrees[i]
        others = [v for v in range(i+1, n) if degrees[v]]
        choices = ((j,) for j in others) if needed == 1 else (
            (j, k) for pos, j in enumerate(others) for k in others[pos:]
            if j != k or degrees[j] == 2)
        degrees[i] = 0
        for selected in choices:
            for j in selected:
                degrees[j] -= 1
                edges.append((i, j))
            yield from rec()
            for j in selected:
                edges.pop()
                degrees[j] += 1
        degrees[i] = needed

    yield from rec()


def neighbors(edges):
    ns = {}
    for i, j in edges:
        ns.setdefault(i, set()).add(j)
        ns.setdefault(j, set()).add(i)
    return ns


def acceptable(support, h, g, F, D):
    forbidden = neighbors(F)
    omitted = neighbors(D)
    blocked = set(forbidden.get(g, ()))
    for v in forbidden.get(h, ()):
        blocked.update(omitted[v])
    return sorted(set(support)-blocked)


def prove_small_graphs():
    checked = Counter()
    for n in range(5, 9):
        for D in double_graphs(n):
            checked[f"graphs_{n}"] += 1
            for other in ((0, 2), (2, 3)):
                F = [(0, 1), other]
                for h, g in ((0, 1), (1, 0)):
                    if (0, 1) not in D:
                        continue
                    S = set(range(2, n))
                    choices = acceptable(S, h, g, F, D)
                    assert choices
                    w = choices[0]
                    for x, y in D:
                        if w not in (x, y) or h in (x, y):
                            continue
                        v = y if x == w else x
                        assert tuple(sorted((w, g))) not in F
                        assert tuple(sorted((h, v))) not in F
                    checked[f"directed_cases_{n}"] += 1
    return checked


def minority_basis(n, zero_masks):
    full = (1 << n)-1
    assert rank(zero_masks) == len(zero_masks)
    special_coordinate = next(i for i in range(n) if all(x & (1 << i) == 0 for x in zero_masks))
    diffs = list(zero_masks)
    for i in range(n):
        if i != special_coordinate and rank(diffs+[1 << i]) > len(diffs):
            diffs.append(1 << i)
    B = [full] + [full ^ d for d in diffs]
    assert rank(B) == n
    return B


def edges_of(B, n):
    return [(i, j) for i, j in combinations(range(n), 2)
            if any(not ((1 << i | 1 << j) & b) for b in B)]


def tight_masks(B, n):
    return [s for s in range(1, (1 << n)-1)
            if sum(x & ~s == 0 for x in B) == s.bit_count()]


@lru_cache(maxsize=512)
def frozen(B, omitted):
    n = len(B)
    pq = [[(x, y) for x in range(n) for y in range(n)
           if B[x]&p and B[y]&p and (B[x]&p) != (B[y]&p)] for p in omitted]
    order = sorted(range(n), key=lambda j: len(pq[j]))
    rows = [[0]*n, [0]*n]

    def visit(depth, used, used2):
        if depth == n:
            return True
        j = order[depth]
        for x, y in pq[j]:
            if used & (1 << x) or used2 & (1 << y):
                continue
            rows[0][j], rows[1][j] = B[x], B[y]
            if visit(depth+1, used | (1 << x), used2 | (1 << y)):
                return True
        return False

    assert visit(0, 0, 0)
    return tuple(map(tuple, rows))


def majority_rows(omitted, n):
    left = [{1 << i for i in range(n) if not (p & (1 << i))} for p in omitted]
    rows = []
    for _ in range(n-2):
        owner = {}
        def augment(j, seen):
            for label in sorted(left[j]-seen):
                seen.add(label)
                if label not in owner or augment(owner[label], seen):
                    owner[label] = j
                    return True
            return False
        assert all(augment(j, set()) for j in range(n))
        row = [0]*n
        for x, j in owner.items():
            row[j] = x
            left[j].remove(x)
        rows.append(tuple(row))
    return tuple(rows)


def omission(rows):
    full = (1 << len(rows))-1
    return tuple(full ^ sum(set(col)) for col in zip(*rows[2:]))


def deficit(rows):
    n = len(rows)
    losses = [n-rank(col) for col in zip(*rows)]
    return sum(losses), next((j for j, v in enumerate(losses) if v), None)


def swap(rows, r, a, b):
    result = list(rows)
    row = list(result[r])
    row[a], row[b] = row[b], row[a]
    result[r] = tuple(row)
    return tuple(result)


def push(rows, j, w, h, protect=None):
    arcs = {}
    for r, row in enumerate(rows[2:], 2):
        a, b = row.index(w), row.index(h)
        arcs.setdefault(a, []).append((r, a, b))
    paths = []
    for step in arcs[j]:
        path = [step]
        while path[-1][2] in arcs:
            tail = arcs[path[-1][2]]
            assert len(tail) == 1 and tail[0] not in path
            path += tail
        if all(x[2] != protect for x in path):
            paths.append(path)
    assert paths
    return min(paths, key=len)


def solve(original, preferred=None):
    rows = original
    n = len(rows)
    B = tuple(sorted(rows[0]))
    F = edges_of(B, n)
    trace, phases = [], Counter()
    def move(r, a, b, name):
        nonlocal rows
        rows = swap(rows, r, a, b)
        phases[name] += 1
        trace.append((r, a, b))
        assert deficit(rows)[0] <= 1
    dl, d = deficit(rows)
    assert dl == 1
    maj = [row[d] for row in rows[2:]]
    if len(set(maj)) != n-2:
        w = next(v for v in maj if maj.count(v) == 2)
        col = [r[d] for r in rows]
        h = next(v for v in rows[2] if rank(col+[v]) == n)
        for r, a, b in push(rows, d, w, h):
            move(r, a, b, "duplicate_cleanup")
            if not deficit(rows)[0]:
                return trace, phases
    before = None
    qinitial = None
    while deficit(rows)[0]:
        om = omission(rows)
        assert all(x.bit_count() == 2 for x in om)
        D = [tuple(i for i in range(n) if p & (1 << i)) for p in om]
        q = sum(edge in F for edge in D)
        if before is not None:
            assert q < before
            phases["strict_edge_decrease"] += 1
        else:
            qinitial = q
        before = q
        T = preferred if preferred is not None else frozen(B, om)
        preferred = None
        assert deficit(T+rows[2:])[0] == 0
        phase_moves = 0
        while deficit(rows)[0]:
            _, d = deficit(rows)
            col = [r[d] for r in rows]
            r = next((r for r in (0, 1) if rank(col[:r]+[T[r][d]]+col[r+1:]) == n), None)
            if r is None:
                break
            move(r, d, rows[r].index(T[r][d]), "minority_sort")
            phase_moves += 1
        assert phase_moves <= 2*(n-1)
        if not deficit(rows)[0]:
            break
        _, d = deficit(rows)
        z, = [r[d] for r in rows[:2] if r[d]&om[d] == 0]
        h = next(i for i in D[d] if rank([r[d] for r in rows]+[1 << i]) == n)
        g = sum(D[d])-h
        support = [i for i in range(n) if z & (1 << i)]
        choices = acceptable(support, h, g, F, D)
        assert choices
        w = 1 << choices[0]
        row = next(i for i in range(2, n) if rows[i][d] == w)
        j = rows[row].index(1 << h)
        move(row, d, j, "opening")
        if not deficit(rows)[0]:
            break
        if sum(r[j] == w for r in rows[2:]) == 2:
            route = push(rows, j, w, 1 << h, protect=d)
            assert len(route) <= n-3
            for r, a, b in route:
                move(r, a, b, "protected_arc")
                if not deficit(rows)[0]:
                    break
    assert len(trace) <= (n-2)//2+2*(n-1)+qinitial*(3*n-4)
    return trace, phases


def replay():
    rng = random.Random(240612)
    counts, results, witness = Counter(), {}, None
    for n, zero_masks in ((5, [3, 5]), (5, [3, 12]), (6, [3, 5]),
                          (7, [3, 12]), (8, [7]), (9, [7])):
        B = minority_basis(n, zero_masks)
        F = edges_of(B, n)
        fname = f"{n}:{zero_masks}"
        local = Counter()
        # Two copies of the first exceptional omission; other labels make a cycle.
        om = (3, 3)+tuple((1 << i)|(1 << (2+(i-1)%(n-2))) for i in range(2, n))
        blue = majority_rows(om, n)
        T = frozen(tuple(sorted(B)), om)
        zero = T+blue
        assert deficit(zero)[0] == 0
        # Force an exceptional residual loop. Vary the cycle orientation in the target.
        starts = []
        for r in (0, 1):
            for j in range(n):
                if T[r][j] & 3:
                    continue
                for d in (0, 1):
                    state = swap(zero, r, d, j)
                    if deficit(state)[0] != 1:
                        continue
                    for flip in (False, True):
                        pref = [list(rr) for rr in T]
                        if flip:
                            cycle, v = [], d
                            while v not in cycle:
                                cycle.append(v)
                                v = T[1].index(T[0][v])
                            for v in cycle:
                                pref[0][v], pref[1][v] = pref[1][v], pref[0][v]
                        starts.append((state, tuple(map(tuple, pref))))
        state = zero
        for _ in range(220):
            a, b = rng.sample(range(n), 2)
            changed = swap(state, rng.randrange(n), a, b)
            loss = deficit(changed)[0]
            if loss <= 1:
                state = changed
            if loss == 1:
                starts.append((state, None))
        for state, pref in starts:
            trace, phases = solve(state, pref)
            local["starts"] += 1
            local["longest"] = max(local["longest"], len(trace))
            counts.update(phases)
            if phases["protected_arc"] and phases["strict_edge_decrease"] and witness is None:
                witness = dict(rows=state, target=pref, F=F, swaps=trace, phases=dict(phases))
        results[fname] = local
    assert all(counts[p] for p in ("duplicate_cleanup", "opening", "protected_arc", "strict_edge_decrease"))
    assert witness and len(witness["F"]) >= 2
    return dict(cases=results, phases=counts, physical_witness=witness)


def degree_boundary():
    # Fix h=0,g=1. Only their neighborhoods enter the safe-choice condition.
    # Enumerate every compatible local neighborhood at maximum degree two.
    n = 7
    directed_cases = 0
    labels = set(range(n))
    for D in double_graphs(n):
        if (0, 1) not in D:
            continue
        for zextra in [None]+list(range(2, n)):
            Z = {0, 1} if zextra is None else {0, 1, zextra}
            possible = [None]+list(labels-Z) if len(Z) == 2 else [None]
            for a in possible:
                for b in possible:
                    F = list(combinations(sorted(Z), 2))
                    if a is not None:
                        F.append((0, a))
                    if b is not None:
                        F.append((1, b))
                    assert acceptable(labels-Z, 0, 1, F, D)
                    directed_cases += 1
    return dict(rank=n, maximum_degree=2, directed_cases=directed_cases)


def clique_examples():
    results = {}
    for n, k in ((7, 3), (8, 3), (10, 4), (12, 4), (13, 5), (16, 5)):
        B = minority_basis(n, [(1 << k)-1])
        assert set(edges_of(B, n)) == set(combinations(range(k), 2))
        assert not tight_masks(B, n)
        results[n] = dict(k=k, edges=k*(k-1)//2)
    return results


if __name__ == "__main__":
    print(json.dumps(dict(omission_checks=prove_small_graphs(), degree_boundary=degree_boundary(), clique=clique_examples(), replay=replay()), indent=2))
