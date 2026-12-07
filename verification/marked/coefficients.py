"""Exact prescribed coefficients. No numerical tolerances or random choices."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import gcd


def inputs(a, b, c, seed, pattern, sparsity, field):
    n, d = a+b+c, b+c
    blocks = [tuple((i+k) % n for k in range(d)) for i in range(n)]
    if pattern:
        left = n//2
        assert min(left, n-left) >= d
        blocks = [[(i+k) % left if i < left else left+(i-left+k) % (n-left)
                   for k in range(d)] for i in range(n)]
        for k in range(pattern):
            i, j, h = k % left, left+k % (n-left), 2*k % d
            blocks[i][h], blocks[j][h] = blocks[j][h], blocks[i][h]
    assert all(len(set(row)) == d for row in blocks)
    assert sorted(Counter(j for row in blocks for j in row).values()) == [d]*n
    if sparsity == 400:
        assert (a,b,c) == (8,3,8)
        masks = [1027, 33, 258, 22, 132, 1537, 97, 12, 52, 260, 513, 193, 1026, 34, 772, 25, 386, 10, 68]
        return blocks, [[mask >> j & 1 for j in range(d)] for mask in masks]
    u = seed+1
    matrix = []
    units=[v for v in range(1,n) if gcd(v,n)==1]
    for i in range(n):
        row = []
        for j in range(d):
            u = 16807*u % 2147483647
            if sparsity >= 200:
                g, width = (j,b) if j<b else (j-b,c)
                uidx, shift = (seed//7+2,seed%5) if j<b else (seed//3+3,seed//11)
                t=(units[uidx%len(units)]*i+shift)%n
                on=t*width<(g+1)*n and (t+1)*width>g*n
                on=on or (u//256)%100<sparsity%100
                value=(1 if sparsity>=300 else 1+(u//17)%(15 if field else 4)) if on else 0
            elif sparsity >= 100:
                value = 0 if u % 3 == 1 else 1 + (u//31) % (15 if field else 4)
            else:
                value = u % 16 if field else u % 3-1
            row.append(0 if sparsity < 200 and (u//256) % 100 < sparsity % 100 else value)
        matrix.append(row)
    return blocks, matrix


def product16(a, b):
    v = 0
    while b:
        if b & 1:
            v ^= a
        b >>= 1
        a <<= 1
        if a & 16:
            a ^= 19
    return v


GF = [[product16(i,j) for j in range(16)] for i in range(16)]


def terms(blocks, matrix, b, field):
    @lru_cache(None)
    def minor(rows, left):
        start = 0 if left else b
        a = [list(matrix[i][start:start+len(rows)]) for i in rows]
        prev, sign = 1, 1
        for i in range(len(rows)-1):
            j = next((j for j in range(i,len(rows)) if a[j][i]),None)
            if j is None:return 0
            if i!=j:
                a[i],a[j] = a[j],a[i]
                sign = -sign
            pivot=a[i][i]
            for j in range(i+1,len(rows)):
                for k in range(i+1,len(rows)):
                    if field:
                        a[j][k]=GF[GF[pivot][a[j][k]] ^ GF[a[j][i]][a[i][k]]][GF[prev].index(1)]
                    else:
                        num=pivot*a[j][k]-a[j][i]*a[i][k]
                        assert num%prev==0
                        a[j][k]=num//prev
            prev=pivot
        return a[-1][-1] if field else sign*a[-1][-1]
    factors = []
    for block in blocks:
        factor = []
        for pos in combinations(range(len(block)), b):
            first = tuple(block[k] for k in pos)
            second = tuple(j for j in block if j not in first)
            v, w = minor(first, True), minor(second, False)
            sign = (-1)**(sum(pos) - b*(b-1)//2)
            value = GF[v][w] if field else sign*v*w
            if value:
                factor.append((sum(1 << (4*j) for j in first), value))
        factors.append(factor)
    return factors


def compute(params, reverse=False):
    a,b,c,seed,pattern,sparsity,field = params
    n = a+b+c
    blocks, matrix = inputs(*params)
    factors = terms(blocks, matrix, b, field)
    if reverse:
        factors.reverse()
    unit = sum(1 << (4*j) for j in range(n))
    goal, guard = b*unit, 8*unit
    possible, required = [0]*n, [0]*n
    bounds = []
    for f in reversed(factors):
        if not f:
            return 0, 0
        high = [b-k for k in required]
        if min(high) < 0:
            return 0, 0
        upper = guard + sum(x << (4*j) for j,x in enumerate(high))
        lower = guard - sum(max(0,b-x) << (4*j) for j,x in enumerate(possible))
        bounds.append((lower,upper))
        common, any_term = f[0][0], 0
        for key, _ in f:
            common &= key
            any_term |= key
        for j in range(n):
            required[j] += common >> (4*j) & 1
            possible[j] += any_term >> (4*j) & 1
    poly, peak = {0:1}, 1
    for f, (lower, upper) in zip(factors,reversed(bounds)):
        out = {}
        for old, coefficient in poly.items():
            for key, value in f:
                e = old + key
                if (upper-e) & (lower+e) & guard != guard:
                    continue
                if field:
                    out[e] = out.get(e,0) ^ GF[coefficient][value]
                else:
                    out[e] = out.get(e,0) + coefficient*value
        assert len(out) < 600000, "certificate frontier limit"
        peak = max(peak,len(out))
        poly = {k:v for k,v in out.items() if v}
    return poly.get(goal,0), peak
