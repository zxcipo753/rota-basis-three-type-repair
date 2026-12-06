"""Look for an odd integral coefficient by evaluating the auxiliary weights over GF(16)."""
from itertools import combinations


def evaluate(N,U,s,K):
    degree=len(U[0])
    n=len(N); pw=[1<<(4*j) for j in range(n)]
    degrees=[0]*n; poly={0:1}
    for J in N:
        for j in J:degrees[j]+=1
        terms=[]
        for S in combinations(J,s):
            T=[i for i in J if i not in S]
            v=K.mul[K.det([U[i][:s] for i in S])][K.det([U[i][s:] for i in T])]
            if v:terms.append((sum(pw[i] for i in S),v))
        if not terms:return 0
        nxt={}
        for mon,c in poly.items():
            for shift, val in terms:
                k=mon+shift
                nxt[k]=nxt.get(k,0)^K.mul[c][val]
        poly={k:v for k,v in nxt.items() if v and all(s-degree+degrees[j]<=((k>>(4*j))&15)<=s for j in J)}
        assert len(poly)<350000
    return poly.get(s*sum(pw),0)
