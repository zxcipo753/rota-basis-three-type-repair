"""Exact integers for cyclic and two-sided placements; no numerical tolerances."""
from itertools import combinations, permutations
from random import Random
from collections import Counter
import json


def det(matrix):
    a = [list(row) for row in matrix]
    n = len(a)
    sign, prev = 1, 1
    for k in range(n-1):
        k0 = next((i for i in range(k, n) if a[i][k]), n)
        if k0 == n:
            return 0
        if k0 != k:
            a[k], a[k0] = a[k0], a[k]
            sign = -sign
        for i in range(k+1, n):
            for j in range(k+1, n):
                p = a[i][j]*a[k][k]-a[i][k]*a[k][j]
                value, rem = divmod(p, prev)
                assert rem == 0
                a[i][j] = value
        prev = a[k][k]
    return sign*a[-1][-1] if n else 1


def rank_mod(vectors, p):
    rows = [list(v) for v in vectors]
    k = 0
    for j in range(len(rows[0]) if rows else 0):
        q = next((v for v in range(k, len(rows)) if rows[v][j] % p), None)
        if q is None:
            continue
        rows[k], rows[q] = rows[q], rows[k]
        inv = pow(rows[k][j] % p, -1, p)
        pivot = [(e*inv) % p for e in rows[k]]
        for i in range(k+1, len(rows)):
            factor = rows[i][j]
            rows[i] = [(x-y*factor) % p for x, y in zip(rows[i], pivot)]
        k += 1
    return k


def normal(cols):
    n = len(cols)+1
    v = [(-1)**i*det([list(x[:i])+list(x[i+1:]) for x in cols]) for i in range(n)]
    assert all(sum(x*y for x, y in zip(a, v)) == 0 for a in cols)
    return v


def axes(n):
    return [tuple(int(i == j) for j in range(n)) for i in range(n)]


def cyclic(A, B):
    n = len(A)
    m = n//2
    return [[A[(j-i)%n] for i in range(1, m+1)]+[B[(j+i)%n] for i in range(1, m+1)]
            for j in range(n)]


def two_sided(A, B, P, Q, a, b):
    n = len(A)
    R = [i for i in range(n) if i not in P]
    T = [i for i in range(n) if i not in Q]
    grp1 = [[A[i] for i in P]+[B[j] for j in T if j != t] for t in T if t != b]
    grp2 = [[B[j] for j in Q]+[A[i] for i in R if i != r] for r in R if r != a]
    star = [A[i] for i in R if i != a]+[B[j] for j in T if j != b]
    return grp1+grp2+[star]


def lift_even_blocks(m):
    # An odd-rank instance with a common point. In the contraction choose
    # two independent rank-m components. Each contains two arbitrary bases.
    n = 2*m+1
    rng = Random(2007+m)
    A = axes(n)
    B = []
    for block in range(2):
        while True:
            matrix = [[rng.randrange(17) for _ in range(m)] for _ in range(m)]
            if det(matrix) % 17:
                break
        for v in matrix:
            coords = [0]*n
            coords[block*m:block*m+m] = v
            coords[-1] = rng.randrange(17)
            B.append(tuple(coords))
    B.append(A[-1])
    U, V = [], []
    for block in range(2):
        subset = range(block*m, (block+1)*m)
        half = list(subset)[:m//2]
        for chosen in combinations(subset, m//2):
            u = [(A[i], 0) for i in half]+[(B[i], 1) for i in chosen]
            v = [(A[i], 0) for i in subset if i not in half]
            v += [(B[i], 1) for i in subset if i not in chosen]
            if all(rank_mod([x[:-1] for x, _ in t], 17) == m for t in (u, v)):
                U.append(u)
                V.append(v)
                break
        else:
            raise AssertionError("balanced component split")
    cols = [U[0]+U[1]]
    for i in range(2):
        for k in range(m):
            known = V[1-i]+[u for j, u in enumerate(U[i]) if j != k]
            a = sum(c == 0 for _, c in known)
            assert a in (m-1, m)
            cols.append(known+[(A[-1], int(a == m))])
    for color, base in ((0, A), (1, B)):
        assert Counter(x for col in cols for x, side in col if side == color) == Counter(base*m)
    out = [normal([x for x, _ in col]) for col in cols]
    assert rank_mod(out, 17) == n
    return n


def check():
    cube = [(1,1,1), (1,2,4), (1,4,2)]
    assert det(cube) % 7
    vals = [det([normal([axes(3)[j], B[j]]) for j in range(3)]) % 7 for B in permutations(cube)]
    assert vals == [0]*6
    dense = {}
    for m in range(1, 6):
        n = 2*m+1
        A = axes(n)
        assert abs(det([normal(c) for c in cyclic(A, A)])) == 1
        t = [i%3+1 for i in range(n)]
        B = [tuple(a+t[i] for a in row) for i, row in enumerate(A)]
        val = abs(det([normal(c) for c in cyclic(A, B)]))
        expected = [[int(i == j)*(1+sum(t[(i+k)%n] for k in range(1, m+1)))-
                     (t[j] if (j-i)%n in range(1, m+1) else 0) for j in range(n)] for i in range(n)]
        assert val == abs(det(expected)) and val
        dense[n] = val
    m, n = 4, 9
    A = axes(n)
    B = [tuple(x+1 for x in a) for a in A]
    P = list(range(m))
    R = list(range(m, n))
    examined = 0
    for Q in combinations(range(n), m):
        T = [i for i in range(n) if i not in Q]
        if not det([A[i] for i in P]+[B[i] for i in T]) or not det([B[i] for i in Q]+[A[i] for i in R]):
            continue
        for a in R:
            for b in T:
                star = two_sided(A, B, P, Q, a, b)[-1]
                assert not any(normal(star))
                examined += 1
    assert examined
    return dict(cube_root_mod_7=vals, positive_rank_one= dense,
                rank9_admissible_stars_with_fixed_P=examined,
                even_block_lifts=[lift_even_blocks(m) for m in (2,4,6)])


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
