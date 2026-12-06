"""Check normalized alternating identities by exterior multiplication over the integers."""
from functools import lru_cache
from itertools import combinations, permutations
from math import factorial
from random import Random
import json
from bracket_identity import coefficient, sign


def layout(m):
    n=2*m+1
    axes=[]
    for s in range(m):
        rest=sorted(set(range(n)) - {s,(s+1)%m,m+s})
        axes.extend((tuple(sorted([s]+rest[:m-1])),tuple(sorted([s]+rest[m-1:]))))
    return axes+[tuple(range(m,2*m))]


def det(matrix):
    if not matrix:return 1
    a=[list(row) for row in matrix]
    k=len(a); s=prev=1
    for i in range(k-1):
        j=next((j for j in range(i,k) if a[j][i]),None)
        if j is None:return 0
        if i!=j:
            a[i],a[j]=a[j],a[i]
            s=-s
        pivot=a[i][i]
        for j in range(i+1,k):
            for h in range(i+1,k):
                a[j][h]=(pivot*a[j][h]-a[j][i]*a[i][h])//prev
        prev=pivot
    return s*a[-1][-1]


@lru_cache(None)
def shuffle(a,b):
    if a&b:return 0
    parity=0
    while a:
        bit=a&-a
        parity^=((bit-1)&b).bit_count()%2
        a-=bit
    return -1 if parity else 1


def wedge(f,g):
    answer={}
    for a,x in f.items():
        for b,y in g.items():
            z=shuffle(a,b)
            if z:
                u=a|b
                answer[u]=answer.get(u,0)+z*x*y
    return {a:x for a,x in answer.items() if x}


def sum_identity(A, B):
    # Sum over all normalized assignments in bundles, using bilinearity to group the
    # two private column forms before taking their wedge with the other groups.
    n=len(B); m=n//2; ids=tuple(range(n))
    @lru_cache(None)
    def normal(j, js):
        axes=A[j]; row={}
        for k in set(ids)-set(axes):
            rr=tuple(sorted(set(ids)-set(axes)-(set([k]))))
            value=sign(tuple(axes)+rr+(k,))*det([[B[r][h] for h in js] for r in rr])
            if value:row[1 << k]=value
        return row
    blocks=[]
    for s in range(m):
        bylabel=[]
        for k in ids:
            out={}
            for u in combinations((a for a in ids if a!=k),m):
                v=tuple(a for a in ids if a!=k and a not in u)
                sg=sign(u+v+(k,))
                for e,x in wedge(normal(2*s,u),normal(2*s+1,v)).items():
                    out[e]=out.get(e,0)+sg*x
            bylabel.append({k:v for k,v in out.items() if v})
        blocks.append(bylabel)
    full=(1<<n)-1
    def extend(s, taken, labels, terms):
        if s==m:
            return wedge(terms,normal(n-1,labels)).get(full,0)
        return sum(extend(s+1,taken|{k},labels+(k,),joined) for k in ids if k not in taken
                   if (joined:=wedge(terms,blocks[s][k])))
    return extend(0,set(),(),{0:1})


def run():
    rng=Random(17965152); values={}
    for m in range(2,13):
        signed, count=coefficient(layout(m))
        assert abs(signed)==count==2**m
        values[str(2*m+1)]={"coefficient":signed, "identity_contributions":count}
    alt=((1,2),(4,0),(0,1),(3,4),(2,3))
    assert coefficient(alt)==(-2,6)
    for A in (alt,layout(2),layout(3),layout(4)):
        n=len(A); m=n//2; c=coefficient(A)[0]; results=[]
        for test in range(2 if n==9 else 4):
            B=[[rng.randrange(-2,3) for _ in range(n)] for _ in range(n)]
            if test==0:B[-1]=B[0][:]
            expected=c*det(B)**m
            actual=sum_identity(A,B)
            assert actual==expected
            results.append([det(B),actual])
        values.setdefault("direct_integer",[]).append({"n":n,"scalar":c,"values":results})
    return values


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
