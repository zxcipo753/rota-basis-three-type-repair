"""Integral polarized exterior-form identities; evaluation at the identity matrix."""
from itertools import permutations
from random import Random
import json
from pathlib import Path

def sign(p):
    return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])

def coefficient(A, trace=False):
    n=len(A); m=(n-1)//2
    mask=(1<<n)-1
    axes=[sum(1<<x for x in col) for col in A]
    assert all(len(set(a))==m for a in A)
    assert all(sum(i in a for a in A)==m for i in range(n))
    labels=lambda bit: tuple(i for i in range(n) if bit>>i&1)
    # Each block has two private columns and one slot in the common column.
    opts=[]
    for j in range(0,2*m,2):
        choices=[]
        for k in labels(mask^axes[j]):
            u=mask^axes[j]^(1<<k)
            for l in labels(mask^axes[j+1]):
                v=mask^axes[j+1]^(1<<l)
                if k==l or u&v: continue
                t=mask^u^v
                if t&axes[-1]:continue
                ti=t.bit_length()-1
                x,y=labels(u),labels(v)
                s=sign(x+y+(ti,))*sign(tuple(A[j])+x+(k,))*sign(tuple(A[j+1])+y+(l,))
                choices.append((k,l,ti,s))
        opts.append(choices)
    def rec(s,used,last,missing,free,mul):
        if s==m:
            k=(mask^used).bit_length()-1
            if k<0 or (axes[-1]|last)&(1<<k) or (axes[-1]|last).bit_count()!=2*m:return (0,0)
            return (mul*sign(tuple(A[-1])+free+(k,))*sign(missing+(k,)),1)
        val=cnt=0
        for k,l,t,z in opts[s]:
            b=(1<<k)|(1<<l); tail=1<<t
            if b&used or last&tail: continue
            c,h=rec(s+1,used|b,last|tail,missing+(k,l),free+(t,),mul*z)
            val+=c;cnt+=h
        return val,cnt
    return rec(0,0,0,(),(),1)

def sample(n,seed=1,limit=12000):
    from math import gcd
    r=Random(seed); m=(n-1)//2; best=0; hits={}
    standard=[tuple((j+i)%n for i in range(m)) for j in range(n)]
    for it in range(limit):
        if it<min(1000,limit//2):
            cols=standard.copy();r.shuffle(cols)
        else:
            rows=[]
            for k in range(m):
                for _ in range(400):
                    p=r.sample(range(n),n)
                    if all(all(p[i]!=rr[i] for rr in rows) for i in range(n)):break
                else:break
                rows.append(p)
            if len(rows)!=m:continue
            cols=[tuple(sorted(row[j] for row in rows)) for j in range(n)]
        a,k=coefficient(cols)
        if a and (not best or gcd(best,a)<best):
            hits[it]=(cols,a,k)
            best=gcd(best,a)
            print(n,it,a,k,'gcd',best,cols,flush=True)
            if best==1:break
    return hits

if __name__=='__main__':
    for n in (5,7,9):
        print(n,'cyclic',coefficient([tuple((j+i)%n for i in range(n//2)) for j in range(n)]),flush=True)
        sample(n,7,1200 if n!=9 else 400)
