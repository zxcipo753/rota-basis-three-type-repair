"""Direct determinant tests independent of the polynomial coefficient routines."""
from functools import lru_cache
from itertools import permutations, combinations
from pathlib import Path
from random import Random
import json
from exterior import det

ROOT=Path(__file__).resolve().parent
S=tuple(permutations(range(5)))
C=tuple((i,(i+1)%5) for i in range(5))
D1=[C[i] for i in (0,1,3,4,2)]
D2=[C[i] for i in (0,2,4,1,3)]


class Field:
    def __init__(self,q):
        self.q=q
        p,d,modulus={8:(2,3,[1,1,0]),9:(3,2,[1,0]),16:(2,4,[1,1,0,0])}.get(q,(q,1,[0]))
        self.p=p
        digits=lambda k:[(k//p**i)%p for i in range(d)]
        pack=lambda a:sum((x%p)*p**i for i,x in enumerate(a))
        self.add=[[pack([a+b for a,b in zip(digits(x),digits(y))]) for y in range(q)] for x in range(q)]
        self.neg=[pack([-x for x in digits(i)]) for i in range(q)]
        def mul(x,y):
            t=[0]*(2*d-1)
            for i,a in enumerate(digits(x)):
                for j,b in enumerate(digits(y)):
                    t[i+j]+=a*b
            for i in reversed(range(d,len(t))):
                for j,m in enumerate(modulus):t[i-d+j]-=t[i]*m
            return pack(t[:d])
        self.mul=[[mul(x,y) for y in range(q)] for x in range(q)]
        self.inv=[0]+[self.mul[x].index(1) for x in range(1,q)]
    def power(self,x,k):
        r=1
        for _ in range(k):r=self.mul[r][x]
        return r
    def det(self,matrix):
        a=[list(v) for v in matrix]; ans=1
        for i in range(len(a)):
            j=next((j for j in range(i,len(a)) if a[j][i]),None)
            if j is None:return 0
            if i!=j:
                a[i],a[j]=a[j],a[i];ans=self.neg[ans]
            ans=self.mul[ans][a[i][i]]
            for j in range(i+1,len(a)):
                scale=self.neg[self.mul[a[j][i]][self.inv[a[i][i]]]]
                if scale:
                    for k in range(i+1,len(a)):
                        a[j][k]=self.add[a[j][k]][self.mul[scale][a[i][k]]]
        return ans


def evaluator(B,K=None):
    axes=[[int(i==j) for i in range(5)] for j in range(5)]
    bcols=list(zip(*B))
    determinant=K.det if K else det
    neg=(lambda x:K.neg[x]) if K else (lambda x:-x)
    @lru_cache(None)
    def normal(a,b,c,d):
        return [determinant([axes[a],axes[b],bcols[c],bcols[d],ek]) for ek in axes]
    def value(A,B):
        # Order the entries canonically and restore their two orientation signs.
        s=False; rows=[]
        for (a,b),(c,d) in zip(A,B):
            s^=(a>b)^(c>d)
            rows.append(normal(min(a,b),max(a,b),min(c,d),max(c,d)))
        x=determinant(rows)
        return neg(x) if s else x
    return value


def original_identities():
    rng=Random(921106)
    out={}
    for p in (0,2,3,5):
        if p==0:G=S;spec=[(-1,C,D1),(1,C,D2)];factor=240
        else:
            G={2:[g for g in S if all((g[j]-j)%5==g[0] for j in range(5))],
               3:[g for g in S if all((g[j]-g[0]-j*(g[1]-g[0]))%5==0 for j in range(5))],
               5:[g for g in S if g[4]==4]}[p]
            spec=json.loads((ROOT/f'identity{p}.json').read_text())['layouts']
            factor=len(G)**2
        answers=[]
        for invertible in (True,False):
            while True:
                X=[[rng.randrange(p) if p else rng.randrange(-2,3) for _ in range(5)] for _ in range(5)]
                if not invertible:X[-1]=X[0][:]
                d=det(X)
                if not invertible or (d%p if p else d):break
            evaluate=evaluator(X)
            val=0
            for weight,A,B in spec:
                rows=[[(g[i],g[j]) for i,j in A] for g in G]
                cols=[[(h[i],h[j]) for i,j in B] for h in G]
                val+=weight*sum(evaluate(a,b) for a in rows for b in cols)
            expected=factor*d*d
            assert (val==expected if p==0 else (val-expected)%p==0)
            answers.append([d,val if p==0 else val%p])
        out[str(p)]=answers
    return out


def structured_tests():
    rng=Random(20261219); out={}
    for q in (7,8,9,11,13,16):
        K=Field(q)
        pts=range(5)
        tested={"identity":[[int(i==j) for j in pts] for i in pts],
                "Vandermonde":[[K.power(i,j) for j in pts] for i in pts],
                "Sylvester minor":[[K.neg[1] if (i&j).bit_count()%2 else 1 for j in pts] for i in pts]}
        # Delete distinct row/column from the Paley conference matrix of order six.
        def paley(i,j):
            if i==j:return 0
            if i==5 or j==5 or (i-j)%5 in (1,4):return 1
            return K.neg[1]
        tested["conference minor"]=[[paley(i,j) for j in range(1,6)] for i in pts]
        root=next((i for i in range(2,q) if K.power(i,5)==1),None)
        if root is not None:tested["Fourier"]=[[K.power(root,i*j) for j in pts] for i in pts]
        while True:
            row=[rng.randrange(q) for j in pts]
            circ=[[row[(j-i)%5] for j in pts] for i in pts]
            if K.det(circ):break
        tested["circulant"]=circ
        for i in range(12):
            while True:
                B=[[rng.randrange(q) for j in pts] for k in pts]
                if K.det(B):break
            tested[f"random {i}"]=B
        counts={}
        for name,B in tested.items():
            if not K.det(B):
                counts[name]="singular input";continue
            val=evaluator(B,K); ans=0
            for attempt in range(6000):
                g,h=rng.choice(S),rng.choice(S)
                template=rng.choice((D1,D2))
                A=[(g[x],g[y]) for x,y in C]; Cb=[(h[x],h[y]) for x,y in template]
                ans=val(A,Cb)
                if ans:break
            assert ans
            counts[name]=ans
        out[str(q)]=counts
    return out


if __name__=='__main__':
    print(json.dumps({"original":original_identities(),"fields":structured_tests()},indent=2))
