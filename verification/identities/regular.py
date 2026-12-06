"""Enumerate rank-five totally unimodular basis pairs and check integral unit prefixes."""
from itertools import combinations, permutations
from random import Random
import json
from exterior import det
from saturated import rank
from matrix_checks import C, D1, D2, S, evaluator

SETS=[tuple(combinations(range(5),k)) for k in range(6)]
PAIRS=[(r,c) for k in range(2,6) for r in SETS[k] for c in SETS[k]]


def sign_frame(cols):
    support=[[int(bool(cols[j]&(1<<i))) for j in range(5)] for i in range(5)]
    equations={}
    for rr,cc in PAIRS:
        if any(sum(support[i][j] for j in cc)!=2 for i in rr):continue
        if any(sum(support[i][j] for i in rr)!=2 for j in cc):continue
        reached={rr[0]}
        while True:
            adjacent={j for i in reached for j in cc if support[i][j]}
            ext={i for j in adjacent for i in rr if support[i][j]}
            if ext==reached:break
            reached=ext
        if len(reached)!=len(rr):continue
        row=sum(1<<(5*i+j) for i in rr for j in cc if support[i][j])
        rhs=len(rr)%2
        while row:
            p=row.bit_length()-1
            if p not in equations:
                equations[p]=(row,rhs);break
            other,t=equations[p];row^=other;rhs^=t
        if not row and rhs:return None
    signs=0
    for i,(row,rhs) in sorted(equations.items()):
        if ((signs&row).bit_count()+rhs)%2:signs|=1<<i
    B=[[(-1 if signs>>(5*i+j)&1 else 1)*support[i][j] for j in range(5)] for i in range(5)]
    if any(abs(det([[B[i][j] for j in cc] for i in rr]))>1 for rr,cc in PAIRS):return None
    return B


def run():
    trans=[[sum(1<<g[j] for j in range(5) if x>>j&1) for x in range(32)] for g in S]
    seen=set(); count=regular=mass=worst=0; rng=Random(632432)
    for b in combinations(range(1,32),5):
        if b in seen or rank(b)<5:continue
        orbit={tuple(sorted(t[i] for i in b)) for t in trans}
        seen.update(orbit);count+=1;B=sign_frame(b)
        if B is None:continue
        assert abs(det(B))==1
        regular+=1;mass+=len(orbit);value=evaluator(B)
        for tries in range(1,5001):
            g,h=rng.choice(S),rng.choice(S)
            A=[(g[i],g[j]) for i,j in C]
            Z=[(h[i],h[j]) for i,j in rng.choice((D1,D2))]
            if abs(value(A,Z))==1:break
        else:raise AssertionError(("unit prefix missing",b))
        worst=max(worst,tries)
    assert (count,len(seen))==(885,83328)
    return dict(binary_orbits=count,binary_mass=len(seen),TU_orbits=regular,TU_mass=mass,
                longest_search=worst)


if __name__=='__main__':print(json.dumps(run(),indent=2))
