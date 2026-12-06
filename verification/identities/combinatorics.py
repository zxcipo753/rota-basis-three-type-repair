"""Recheck orbit totals, factor every certificate into physical rows, and test the small norm."""
from collections import Counter
from itertools import permutations, product
import json
from pathlib import Path
import check_identities as direct
from symmetry import expand, monomials, CYCLE
from short_identity import orbit
from exterior import layout

BASE=Path(__file__).resolve().parent


def factor(columns):
    n=len(columns)
    left=[set(l) for l in columns]
    d=len(columns[0])
    assert all(len(v)==d for v in left)
    assert all(sum(x in col for col in left)==d for x in range(n))
    result=[]
    for _ in range(d):
        owner={}
        def match(col,seen):
            for x in sorted(left[col]):
                if x in seen:continue
                seen.add(x)
                if x not in owner or match(owner[x],seen):
                    owner[x]=col
                    return True
            return False
        for col in range(n):assert match(col,set())
        row=[None]*n
        for x,col in owner.items():
            row[col]=x
            left[col].remove(x)
        assert sorted(row)==list(range(n))
        result.append(row)
    assert all(sorted(r[j] for r in result)==sorted(col) for j,col in enumerate(columns))
    return result


def check_even_coefficients():
    shapes=(CYCLE,((0,1),(0,1),(2,3),(3,4),(4,2)))
    verified=[]
    for A in shapes:
        values=Counter()
        for k in permutations(range(5)):
            if any(u in a for u,a in zip(k,A)):continue
            residual=[set(range(5))-set(a)-{u} for a,u in zip(A,k)]
            occ=[[j for j in range(5) if i in residual[j]] for i in range(5)]
            assert all(len(col)==2 for col in occ)
            for choice in product(*occ):
                t=tuple(choice.count(i) for i in range(5))
                values[t]+=1
        capacities=[a for a in product(range(3),repeat=5) if sum(a)==5]
        assert all(values[a]%2==0 for a in capacities)
        verified.append(len(capacities))
    return verified


def run():
    C=CYCLE
    B1=[C[k] for k in (0,1,3,4,2)]
    B2=[C[k] for k in (0,2,4,1,3)]
    p1,p2=expand(C,B1),expand(C,B2)
    types,T=monomials()
    part=sorted(set(types.values()))
    def totals(P):
        c=Counter()
        for k,v in P.items():c[types[k]]+=v
        return [c[t] for t in part]
    t1,t2,tt=map(totals,[p1,p2,T])
    assert t1==[-1,10,-20,-5,20,0,-4] and t2==[1,-10,20,25,-40,-40,44]
    assert [60*(b-a) for a,b in zip(t1,t2)]==tt
    orb={k:orbit(k) for k in types}
    classes=sorted(set(orb.values())-{None})
    c=Counter()
    for k,v in p1.items():c[orb[k]]+=v
    residues=[c[o] for o in classes]
    assert residues==[-1,-10,0,20,-10,0,10,-10,-6,2]
    left,right=direct.monoterm_action()
    poly=direct.prefix(C,B1)
    for G,action in [(direct.subgroup(0),left),(direct.subgroup(2),right)]:
        q=Counter()
        for g in G:
            for k,v in poly.items():
                i,j=direct.factors[k]
                q[direct.table[action[g][i]][action[g][j]]]+=v
        poly={k:v%2 for k,v in q.items() if v%2}
    assert all(poly.get(k,0)==v%2 for k,v in direct.target.items())
    physical=0
    for p in (2,3,5):
        for _,A,B in json.loads((BASE/f'identity{p}.json').read_text())["layouts"]:
            factor(A);factor(B);physical+=1
    repeated=[(4,1),(4,1),(2,3),(3,0),(0,2)]
    sample=factor(repeated)
    for m in range(2,13):factor(layout(m))
    return {"monomials":len(types),"integer_orbit_totals":[t1,t2,tt],
            "mod_two_orbit_totals":residues,"mod_two_labelled_terms":len(poly),
            "checked_modular_layouts":physical,"repeated_pair_rows":sample,"even_capacity_vectors":check_even_coefficients()}


if __name__=='__main__':print(json.dumps(run(),indent=2))
