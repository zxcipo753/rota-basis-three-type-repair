"""Sharp full-flag graphic examples. Uses zero-based row/column indices."""

from collections import deque
from itertools import combinations
import json

from flag_repair import repair
from replay import graphic_rank


def instance(n):
    assert n >= 3
    m = n // 2
    # Suppress vertex 0 in the binary incidence vector of the edge.
    # Level 1 is edge 01, level 2 is either 02 or (in row 0) edge 12.
    rows = [[1, 3 if i == 0 else 2] + [1 << j for j in range(2, n)] for i in range(n)]
    cols = [[(c-i) % n for i in range(n)] for c in range(n)]
    for i in range(m):
        cols[i][i], cols[(i+1) % n][i] = 1, 0
    return rows, cols


def defect(rows, cols):
    n = len(rows)
    return sum(n - graphic_rank([rows[i][level] for i, level in enumerate(col)], n) for col in cols)


def swap(cols, row, a, b):
    cols[a][row], cols[b][row] = cols[b][row], cols[a][row]


def old_paths(rows, start):
    n = len(rows)
    beta = n//2
    adj = [[] for _ in rows]
    for i, row in enumerate(zip(*start)):
        a, b = row.index(0), row.index(1)
        adj[a].append((i,a,b))
    stack = [(beta, [], {beta})]
    result = []
    while stack:
        a, path, visited = stack.pop()
        if a != 0:
            for arc in adj[a]:
                if arc[2] not in visited:
                    stack.append((arc[2], path + [arc], visited | {arc[2]}))
            continue
        cols = [col.copy() for col in start]
        defects = []
        for row, source, target in reversed(path):
            swap(cols, row, source, target)
            defects.append(defect(rows, cols))
            if defects[-1] > 1:
                break
        result.append({"path_length": len(path), "reverse_defects_until_failure": defects})
    return result


def unrestricted_distance(rows, start):
    # Tests every pair in every row, including all swaps involving bridges.
    n = len(rows)
    encode = lambda cs: tuple(tuple(c) for c in cs)
    key = encode(start)
    queue = deque([(key, 0)])
    seen = {key}
    while queue:
        key, distance = queue.popleft()
        cols = list(map(list, key))
        for row in range(n):
            for a, b in combinations(range(n), 2):
                swap(cols, row, a, b)
                k = encode(cols)
                if k not in seen:
                    d = defect(rows, cols)
                    if d == 0:
                        return distance+1
                    if d == 1:
                        queue.append((k, distance+1))
                        seen.add(k)
                swap(cols, row, a, b)
    raise AssertionError("no zero reachable")


def check(n):
    rows, start = instance(n)
    assert defect(rows, start) == 1
    assert all(graphic_rank(row, n) == n for row in rows)
    checks = []

    def observe(cols, step):
        checks.append(defect(rows, cols))
        assert checks[-1] <= 1

    _, steps = repair(start, observe)
    assert len(steps) == n//2 and checks[-1] == 0
    old = old_paths(rows, start)
    assert sorted(p["path_length"] for p in old) == [n//2, n-n//2]
    if n >= 6:
        assert all(p["reverse_defects_until_failure"][-1] > 1 for p in old)
    output = dict(n=n, width=1, sharp_distance=n//2, old=old, forward_swaps=[
        (s.row, s.source, s.target) for s in steps], forward_defects=checks)
    if n <= 10:
        output["unrestricted_BFS_distance"] = unrestricted_distance(rows, start)
        assert output["unrestricted_BFS_distance"] == n//2
    if n == 8:
        output.update(row_vectors=rows, initial_columns_zero_based_levels=start)
    return output


if __name__ == "__main__":
    print(json.dumps([check(n) for n in (6,7,8,9,10,16,33)], indent=2))
