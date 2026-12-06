"""Exact local tests for two proposed defect-transfer certificates."""
from collections import deque
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"


def binary_rank(values):
    pivots = {}
    for value in values:
        while value:
            b = value.bit_length() - 1
            if b not in pivots:
                pivots[b] = value
                break
            value ^= pivots[b]
    return len(pivots)


def rows_of(name):
    obj = json.loads((DATA / (name + ".json")).read_text())
    return tuple(map(tuple, obj.get("witness", obj)["rows"]))


def swapped(rows, r, i, j):
    row = list(rows[r])
    row[i], row[j] = row[j], row[i]
    return rows[:r] + (tuple(row),) + rows[r+1:]


def defect(rows):
    n = len(rows)
    ranks = [binary_rank(c) for c in zip(*rows)]
    d = n*n - sum(ranks)
    return d, (ranks.index(n-1) if d == 1 else None)


def marked_repair(start, allow_final_return=False):
    """Only source-repairing transfers, with the start and all donors marked."""
    n = len(start)
    def visit(rows, bad, used, remaining):
        col = tuple(row[bad] for row in rows)
        if remaining == 0:
            return None
        for r in range(n):
            rest = col[:r] + col[r+1:]
            if binary_rank(rest) != n-1:
                continue
            for j in range(n):
                if j == bad or (used & (1 << j) and not allow_final_return) or binary_rank(rest+(rows[r][j],)) != n:
                    continue
                other = swapped(rows, r, bad, j)
                d, next_bad = defect(other)
                step = (r,bad,j)
                if d == 0:
                    return [step]
                assert (d,next_bad) == (1,j)
                if used & (1 << j):
                    continue
                part = visit(other,j,used | (1 << j),remaining-1)
                if part is not None:
                    return [step]+part
        return None
    d, beta = defect(start)
    assert d == 1
    for length in range(1,n+int(allow_final_return)):
        path = visit(start,beta,1 << beta,length)
        if path is not None:
            return path
    return None


def pair_potential(rows):
    """Circuit size, then shortest static distance allowing all row targets."""
    n = len(rows)
    d, beta = defect(rows)
    if d == 0:
        return 0,0
    assert d == 1
    cols = list(zip(*rows))
    bad = cols[beta]
    outside = {v for row in rows for v in row if binary_rank(bad+(v,)) == n}
    low = [[i for i in range(n) if rows[i][j] not in outside] for j in range(n)]
    roots = [(r,beta) for r in range(n) if binary_rank(bad[:r]+bad[r+1:]) == n-1]
    queue = deque((a,1) for a in roots)
    seen = set(roots)
    while queue:
        (r,c), dist = queue.popleft()
        for j,value in enumerate(rows[r]):
            if value not in outside:
                continue
            if len(low[j]) < n-1:
                return len(roots),dist
            basis_rows = low[j]
            for i in basis_rows:
                if (i,j) in seen:
                    continue
                rest = [rows[h][j] for h in basis_rows if h!=i]
                if binary_rank(rest+[rows[r][c]]) == n-1:
                    seen.add((i,j))
                    queue.append(((i,j),dist+1))
    raise AssertionError("Static reachability lemma failed")


def local_pairs(rows):
    n = len(rows); out = []
    for r in range(n):
        for i,j in combinations(range(n),2):
            other=swapped(rows,r,i,j)
            if defect(other)[0] <= 1:
                out.append(((r,i,j),pair_potential(other)))
    return out


def replay_pairs(rows,path):
    history = [pair_potential(rows)]
    for r,i,j in path or []:
        rows = swapped(rows,r,i,j)
        history.append(pair_potential(rows))
    return history


def check():
    result={}
    for name in ["static_path","graphic5_profile","graphic5_minrise","graphic6_rise"]:
        rows=rows_of(name)
        path=marked_repair(rows)
        first=local_pairs(rows)
        initial=pair_potential(rows)
        result[name]=dict(pair=initial,marked_path=path,profile=replay_pairs(rows,path),
                          legal_first=len(first),descending_first=[m for m,p in first if p<initial],
                          possible_first_pairs=sorted(set(p for _,p in first)))
    w=rows_of("graphic5_profile"); assert result["static_path"]["marked_path"] is not None
    return result


if __name__=="__main__":
    print(json.dumps(check(),indent=2))

