"""A flagless double-star where every coordinate pair is exceptional."""
from itertools import combinations, permutations
import json
from switches import (double_graphs, rank, edges_of, tight_masks, majority_rows,
                      frozen, deficit, swap, push, omission)


def family(n):
    c = n//2
    Y = []   # 0 and 1 are the two branch vertices.
    leaf = 2
    for i in range(n):
        if i == c:
            Y.append((0, 1))
        else:
            Y.append((int(i > c), leaf))
            leaf += 1
    supports = [(1 << i) | (1 << (i+1)) for i in range(n-1)]
    supports.append(1 | (1 << c) | (1 << (n-1)))
    def endpoints(mask):
        odd = set()
        for i, (v, w) in enumerate(Y):
            if mask & (1 << i):
                odd.symmetric_difference_update((v, w))
        assert len(odd) == 2
        return tuple(sorted(odd))
    B = [endpoints(mask) for mask in supports]
    for T in (Y, B):
        reached = {0}
        for _ in range(n):
            for u, v in T:
                if u in reached or v in reached:
                    reached.update((u, v))
        assert len(reached) == n+1
    assert rank(supports) == n and len(edges_of(supports, n)) == n*(n-1)//2
    assert not tight_masks(supports, n)
    return Y, B, tuple(supports)


def certificate():
    n = 5
    _, _, B = family(n)
    for D in double_graphs(n):
        om = tuple((1 << i) | (1 << j) for i, j in D)
        maj = majority_rows(om, n)
        T = frozen(tuple(sorted(B)), om)
        # All stalls must include a projected loop, so no fully loopless pair is tried.
        for x in permutations(B):
            for y in permutations(B):
                rows = (x, y)+maj
                if deficit(rows)[0] != 1:
                    continue
                d = deficit(rows)[1]
                col = [r[d] for r in rows]
                if any(rank(col[:r]+[T[r][d]]+col[r+1:]) == n for r in (0, 1)):
                    continue
                if not any(z & om[d] == 0 for z in (x[d], y[d])):
                    continue
                trials = []
                for h in D[d]:
                    axis = 1 << h
                    if rank(col+[axis]) < n:
                        continue
                    for r in range(2, n):
                        if rank(col[:r]+col[r+1:]) < n-1:
                            continue
                        w = rows[r][d]
                        j = rows[r].index(axis)
                        changed = swap(rows, r, d, j)
                        path = [(r, d, j)]
                        if deficit(changed)[0] and sum(row[j] == w for row in changed[2:]) == 2:
                            for step in push(changed, j, w, axis, protect=d):
                                changed = swap(changed, *step)
                                path.append(step)
                                assert deficit(changed)[0] <= 1
                                if not deficit(changed)[0]:
                                    break
                        trials.append((path, deficit(changed)[0]))
                if not trials or not all(loss == 1 for _, loss in trials):
                    continue
                # Exhibit shortest actual repair from this same state by BFS.
                from collections import deque
                queue = deque([(rows, [])])
                seen = {rows}
                while queue:
                    s, path = queue.popleft()
                    for r in range(n):
                        for a, b in combinations(range(n), 2):
                            step = (r, a, b)
                            t = swap(s, *step)
                            if t in seen:
                                continue
                            v = deficit(t)[0]
                            if v == 0:
                                return dict(Y=family(n)[0],B=B,rows=rows,target=T,
                                            openings=trials,shortest_repair=path+[step])
                            if v == 1:
                                seen.add(t)
                                assert len(seen) < 50000
                                queue.append((t, path+[step]))
                raise AssertionError("no unrestricted repair")
    raise AssertionError("missing obstruction")


if __name__ == "__main__":
    for n in range(5, 16):
        family(n)
    print(json.dumps(certificate(), indent=2))
