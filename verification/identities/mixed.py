"""Integral coefficients for three repeated row types."""
from itertools import combinations
from exterior import det, sign


def coefficient(N,U,s):
    n=len(N); degrees=[0]*n
    poly={tuple(degrees):1}
    for J in N:
        for j in J:degrees[j]+=1
        terms=[]
        for S in combinations(J,s):
            T=tuple(i for i in J if i not in S)
            v=sign(tuple(J.index(i) for i in S+T))*det([U[i][:s] for i in S])*det([U[i][s:] for i in T])
            if v: terms.append((set(S),v))
        nxt={}
        for old,cv in poly.items():
            for S,c in terms:
                if any(old[j]+(j in S)>s or old[j]+(j in S)+2*s-degrees[j]<s for j in J):continue
                e=tuple(x+(j in S) for j,x in enumerate(old))
                nxt[e]=nxt.get(e,0)+cv*c
        poly={e:v for e,v in nxt.items() if v}
        if not poly:return 0
    return poly.get((s,)*n,0)
