"""Compare every labelled monomial in the rank-five identities, over exact rings.

Independent of the coefficient-orbit search. A monomial is an unordered list
of ten matrix-entry indices, or equivalently the union of two matchings.
"""
from collections import Counter
from itertools import permutations, product
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent
P = tuple(permutations(range(5)))
ID = tuple(range(5))
where = {g:i for i,g in enumerate(P)}
sgn = [(-1)**sum(a>b for i,a in enumerate(g) for b in g[i+1:]) for g in P]
atoms = [tuple(5*i+j for i,j in enumerate(g)) for g in P]
number, factors, table, target = {}, [], [], Counter()
for a, m in enumerate(atoms):
    line = []
    for b, n in enumerate(atoms):
        key = tuple(sorted(m+n))
        idx = number.get(key)
        if idx is None:
            idx = len(factors)
            number[key] = idx
            factors.append((a,b))
        line.append(idx)
        target[idx] += sgn[a]*sgn[b]
    table.append(line)


def prefix(A,B):
    # Each 5-by-5 bracket has ordered columns e_a, e_b, B_c, B_d, e_i.
    for layer in (A,B):
        assert len(layer)==5 and all(len(edge)==2 and edge[0]!=edge[1] for edge in layer)
        assert Counter(i for edge in layer for i in edge)==Counter({i:2 for i in ID})
    brackets=[]
    for (a,b),(c,d) in zip(A,B):
        terms=[[] for _ in ID]
        for h,g in enumerate(P):
            if g[0]==a and g[1]==b:
                terms[g[4]].append((5*g[2]+c,5*g[3]+d,sgn[h]))
        brackets.append(terms)
    coeff=Counter()
    for h,g in enumerate(P):
        for term in product(*(brackets[i][g[i]] for i in ID)):
            coords=[]
            v=sgn[h]
            for x,y,z in term:
                coords.extend((x,y))
                v*=z
            coeff[number[tuple(sorted(coords))]]+=v
    return {k:v for k,v in coeff.items() if v}


def monoterm_action():
    # A permutation acts on the two sides of a perfect matching independently.
    right=[]
    left=[]
    for g in P:
        inv=tuple(g.index(i) for i in ID)
        right.append([where[tuple(g[x] for x in h)] for h in P])
        left.append([where[tuple(h[x] for x in inv)] for h in P])
    return left,right


def subgroup(p):
    if p==0:
        return list(range(120))
    if p==2:
        return [i for i,g in enumerate(P) if all((g[k]-k)%5 == g[0] for k in ID)]
    if p==3:
        return [i for i,g in enumerate(P) if all((g[k]-g[0]-k*(g[1]-g[0]))%5==0 for k in ID)]
    if p==5:
        return [i for i,g in enumerate(P) if g[-1]==4]
    raise ValueError(p)


def orbit_sum(poly,G,left,right):
    # Apply the two independent sums successively. No division and no monomial
    # orbit compression take place in this checker.
    for side in (left,right):
        total=Counter()
        for i in G:
            trans=side[i]
            for k,v in poly.items():
                a,b=factors[k]
                total[table[trans[a]][trans[b]]]+=v
        poly={k:v for k,v in total.items() if v}
    return poly


def run():
    C=[(i,(i+1)%5) for i in ID]
    rational=[(-1,C,[C[i] for i in [0,1,3,4,2]]),(1,C,[C[i] for i in [0,2,4,1,3]])]
    left,right=monoterm_action()
    checks={}
    for p in [0,2,3,5]:
        G=subgroup(p)
        spec=rational if p==0 else json.loads((BASE/f'identity{p}.json').read_text())['layouts']
        assert p==0 or len(G)**2%p
        combined=Counter()
        for weight,A,B in spec:
            for i,v in prefix(A,B).items():
                combined[i]+=weight*v
        total=orbit_sum(combined,G,left,right)
        multiple=240 if p==0 else len(G)**2
        diff=[total.get(i,0)-multiple*target[i] for i in range(len(number))]
        assert all((v==0 if p==0 else v%p==0) for v in diff)
        checks[str(p)]={'layouts':len(spec),'group_order':len(G)**2,'rhs_scalar':multiple,
                        'labelled_monomials_checked':len(diff)}
    return checks


if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True,indent=2))
