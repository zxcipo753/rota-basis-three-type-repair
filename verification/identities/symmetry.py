"""Exact integer expansions for rank-five prefix normal determinants."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import factorial
from pathlib import Path
import json

N = 5
PERMS = list(permutations(range(N)))
CYCLE = tuple((i, (i + 1) % N) for i in range(N))
SPLIT = ((0, 1), (0, 1), (2, 3), (3, 4), (4, 2))
SHAPES = [CYCLE, SPLIT]


def sign(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i+1:])


SIGNS = {p: sign(p) for p in PERMS}


def variable(i, j):
    return 1 << (2 * (N*i+j))


def perm_code(p):
    return sum(variable(i, j) for i, j in enumerate(p))


def cycles(p):
    seen = set()
    lengths = []
    for i in range(N):
        if i in seen:
            continue
        j, length = i, 0
        while j not in seen:
            seen.add(j)
            length += 1
            j = p[j]
        lengths.append(length)
    return tuple(sorted(lengths))


def monomials():
    group, target = {}, Counter()
    for p in PERMS:
        inv = tuple(p.index(i) for i in range(N))
        for q in PERMS:
            key = perm_code(p) + perm_code(q)
            type_ = cycles(tuple(inv[j] for j in q))
            if key in group:
                assert group[key] == type_
            group[key] = type_
            target[key] += SIGNS[p] * SIGNS[q]
    return group, target


def expand(A, B):
    forms = []
    for (a, b), (u, v) in zip(A, B):
        row = {}
        for k in set(range(N)) - {a, b}:
            i, j = sorted(set(range(N)) - {a, b, k})
            s = SIGNS[a, b, i, j, k]
            row[k] = ((variable(i, u)+variable(j, v), s),
                      (variable(j, u)+variable(i, v), -s))
        forms.append(row)
    terms = Counter()
    for pi in PERMS:
        if all(k in f for f, k in zip(forms, pi)):
            for chosen in product(*(f[k] for f, k in zip(forms, pi))):
                key, coefficient = 0, SIGNS[pi]
                for mon, s in chosen:
                    key += mon
                    coefficient *= s
                terms[key] += coefficient
    return {k:v for k,v in terms.items() if v}


def rref(rows):
    mat = [list(map(Fraction,row)) for row in rows]
    r = 0
    pivots = []
    for j in range(len(mat[0])):
        i = next((i for i in range(r,len(mat)) if mat[i][j]),None)
        if i is None:
            continue
        mat[r], mat[i] = mat[i], mat[r]
        t = mat[r][j]; mat[r] = [x/t for x in mat[r]]
        for i in range(len(mat)):
            if i != r and mat[i][j]:
                t = mat[i][j]
                mat[i] = [u-t*v for u,v in zip(mat[i],mat[r])]
        pivots.append(j)
        r += 1
    return mat, pivots


def compute():
    group,target = monomials()
    types = sorted(set(group.values()))
    def totals(poly):
        d = Counter()
        for k, v in poly.items():
            d[group[k]] += v
        return [d[t] for t in types]

    target_row = totals(target)
    rows, specs, rank = [], [], 0
    for ia,A in enumerate(SHAPES):
        for ib,base in enumerate(SHAPES):
            for p in PERMS:
                row=totals(expand(A,[base[i] for i in p]))
                newrank = len(rref(rows+[row])[1])
                if newrank>rank:
                    rows.append(row);specs.append((ia,ib,p));rank=newrank
    print('types',types,'target',target_row,'rank',rank,'aug',len(rref(rows+[target_row])[1]))
    print('layouts',specs,'rows',rows)
    if rank==len(rref(rows+[target_row])[1]):
        mat,piv=rref([[r[i] for r in rows]+[t] for i,t in enumerate(target_row)])
        print('coeff', [str(mat[i][-1]) for i in range(rank)])


if __name__=='__main__':
    compute()
