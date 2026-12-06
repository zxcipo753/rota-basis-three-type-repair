"""One-sided row symmetrization, with cyclic relabeling of columns, in characteristic two."""
from itertools import permutations
from collections import Counter
from symmetry import PERMS, SHAPES, expand, monomials
from modular import edges
from math import factorial
import json
from pathlib import Path

def orbit(key):
    byrow=[[] for _ in range(5)]
    for i,j,v in edges(key):
        byrow[i].extend([j]*v)
    pairs=tuple(sorted(tuple(x) for x in byrow))
    if len(set(pairs))!=5:return None
    return min(tuple(sorted(tuple(sorted((a+t)%5 for a in pair)) for pair in pairs)) for t in range(5))

def find():
    groups,target=monomials()
    orb={k:orbit(k) for k in groups}
    keys=sorted(set(orb.values())-{None})
    index={k:1<<i for i,k in enumerate(keys)}
    goal=index[orb[next(k for k in target if target[k]%2)]]
    patterns={}
    for ia,A in enumerate(SHAPES):
        for ib,B in enumerate(SHAPES):
            for p in PERMS:
                S=[B[k] for k in p]
                base=expand(A,S)
                val=0
                for k,coef in base.items():
                    if coef%2 and orb[k] is not None:
                        val^=index[orb[k]]
                if val and val not in patterns:patterns[val]=(ia,ib,p)
    levels={0:[]}
    for x,p in patterns.items():
        for v,path in list(levels.items()):
            if v^x not in levels or len(levels[v^x])>len(path)+1:
                levels[v^x]=path+[p]
    return len(keys),len(patterns),levels.get(goal)
if __name__=='__main__':print(find())
