"""Produce and check characteristic-specific identities for prefix determinants."""
from collections import Counter, deque
from itertools import permutations
from random import Random
from pathlib import Path
import json
from symmetry import N, PERMS, SHAPES, expand, monomials, variable


def subgroup(p):
    if p == 2:
        return [tuple((i+a)%5 for i in range(5)) for a in range(5)]
    if p == 3:
        return [tuple((a*i+b)%5 for i in range(5)) for a in range(1,5) for b in range(5)]
    if p == 5:
        return [g for g in PERMS if g[4] == 4]
    raise ValueError(p)


def edges(key):
    return [(i,j,(key >> (2*(i*N+j))) & 3) for i in range(N) for j in range(N)
            if key & (3 << (2*(i*N+j)))]


def transform(terms, r, c):
    return sum(e*variable(r[i],c[j]) for i,j,e in terms)


def orbit_index(keys, group):
    index, lengths = {}, []
    for k in keys:
        if k in index:
            continue
        e = edges(k)
        orbit = {transform(e,r,c) for r in group for c in group}
        for a in orbit:
            index[a] = len(lengths)
        lengths.append(len(orbit))
    assert len(index) == len(keys)
    return index, lengths


def compress(poly, index, length, p):
    row = [0]*length
    for k, val in poly.items():
        row[index[k]] += val
    return [x % p for x in row]


def reduce_row(row, trace, basis, p):
    for j in sorted(basis):
        z = row[j]
        if not z:
            continue
        vector, old = basis[j]
        row = [(x-z*y)%p for x,y in zip(row,vector)]
        for key, y in old.items():
            trace[key] = (trace.get(key, 0) - z*y) % p
    return row,{k:v for k,v in trace.items() if v}


def witness(p, limit):
    keys,target = monomials()
    G = subgroup(p)
    index,lengths = orbit_index(keys,G)
    goal = compress(target,index,len(lengths),p)
    assert any(goal) and all(s % p for s in lengths)
    rng=Random(20261206+p)
    basis,layouts={},[]
    for attempt in range(1,limit+1):
        A0,B0=rng.choice(SHAPES),rng.choice(SHAPES)
        r,c,pi=[rng.choice(PERMS) for _ in range(3)]
        A=tuple((r[a],r[b]) for a,b in A0)
        B=tuple((c[B0[i][0]],c[B0[i][1]]) for i in pi)
        row=compress(expand(A,B),index,len(lengths),p)
        row,trace=reduce_row(row,{len(layouts):1},basis,p)
        j=next((i for i,x in enumerate(row) if x),None)
        if j is None:
            continue
        layouts.append([A,B])
        unit=pow(row[j],-1,p)
        basis[j]=([x*unit%p for x in row],{k:v*unit%p for k,v in trace.items()})
        rest,tr=reduce_row(goal.copy(),{},basis,p)
        if not any(rest):
            data=dict(p=p, group_order=len(G)**2, monomial_orbits=len(lengths), attempts=attempt,
                      echelon_rank=len(basis), layouts=[[(-v)%p,*layouts[k]] for k,v in sorted(tr.items()) if v])
            print('FOUND',p,attempt,len(basis),len(data['layouts']),len(lengths),flush=True)
            return data
    print('NOT IN SAMPLED SPAN',p,limit,len(basis),len(lengths),flush=True)
    return None


if __name__=='__main__':
    for p in [3,5,2]:
        d=witness(p,1500)
        if d:
            Path(__file__).with_name(f'identity{p}.json').write_text(json.dumps(d,separators=(',',':'))+'\n')
