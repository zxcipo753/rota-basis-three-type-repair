"""Construct and replay individual rank-nine prefixes over binary extension fields."""
import json


class BinaryField:
    def __init__(self, q, modulus):
        self.q = q
        def multiply(a,b):
            v=0
            while b:
                if b&1:v ^= a
                b >>= 1
                a <<= 1
                if a&q:a ^= modulus
            return v
        self.mul = [[multiply(a,b) for b in range(q)] for a in range(q)]
        self.inv = [0]+[r.index(1) for r in self.mul[1:]]

    def det(self, rows):
        a=[list(v) for v in rows]
        d=1
        for i in range(len(a)):
            k=next((k for k in range(i,len(a)) if a[k][i]),None)
            if k is None:return 0
            a[k],a[i]=a[i],a[k]
            d=self.mul[d][a[i][i]]
            for k in range(i+1,len(a)):
                t=self.mul[a[k][i]][self.inv[a[i][i]]]
                if t:
                    for j in range(i+1,len(a)):
                        a[k][j] ^= self.mul[t][a[i][j]]
        return d


def check():
    n=9
    results=[]
    for q,mod in [(4,7),(8,11),(16,19),(32,37),(64,67)]:
        f=BinaryField(q,mod)
        u=971+q
        def uniform(k):
            nonlocal u
            u=16807*u%2147483647
            return u%k
        def order():
            p=list(range(n))
            for j in range(n-1,0,-1):
                k=uniform(j+1)
                p[k],p[j]=p[j],p[k]
            return p
        def power(x,k):
            r=1
            for _ in range(k):r=f.mul[r][x]
            return r
        matrices=[]
        for i in range(4):
            while True:
                X=[[uniform(q) for _ in range(n)] for _ in range(n)]
                if f.det(X):break
            matrices.append(('seed'+str(i),X))
        if q==64:
            g=next(x for x in range(2,q) if power(x,9)==1 and power(x,3)!=1)
            matrices.append(('Fourier',[[power(g,(i*j)%9) for j in range(n)] for i in range(n)]))
        for label,X in matrices:
            assert f.det(X)
            for trial in range(80):
                p,r=(list(range(n)),list(range(n))) if trial==0 else (order(),order())
                normals=[]
                for j in range(n):
                    axes={p[(j+k)%n] for k in range(1,5)}
                    second=[r[(j+k)%n] for k in range(5,9)]
                    row=[]
                    for i in range(n):
                        coords=[k for k in range(n) if k not in axes and k!=i]
                        row.append(0 if i in axes else f.det([[X[k][l] for l in second] for k in coords]))
                    normals.append(row)
                d=f.det(normals)
                if d:break
            assert d
            results.append((q,label,trial,d))
    return {'individual_invertible_pairs':len(results),'certificates':results}

if __name__=='__main__':
    print(json.dumps(check()))
