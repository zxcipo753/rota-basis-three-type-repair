"""Independent coefficient extraction with full masked determinants and reverse label order."""
import json
from itertools import combinations
from math import gcd
from pathlib import Path
from exterior import det


def mul(x,y):
    z=0
    while y:
        if y&1:z^=x
        y>>=1;x<<=1
        if x&16:x^=19
    return z


def df16(a):
    n=len(a);dp={0:1}
    for line in a:
        nxt={}
        for key,x in dp.items():
            for k,y in enumerate(line):
                if y and not key>>k&1:
                    u=key|(1<<k)
                    nxt[u]=nxt.get(u,0)^mul(x,y)
        dp=nxt
    return dp.get((1<<n)-1,0)


def verify_one(a,b,c,ring,seed):
    n=a+b+c;d=b+c; s=seed+1;U=[]
    for j in range(n):
        row=[]
        for g in range(d):
            s=16807*s%2147483647
            row.append(s%3-1 if ring==0 else s%16)
        U.append(row)
    # Four-bit exponents exceed all intermediate exponents in these cases.
    assert d<16
    table={0:1}; done=[0]*n; max_states=0
    for i in reversed(range(n)):
        ix=[(i+j)%n for j in range(d)]
        terms=[]
        for subset in combinations(ix,b):
            mat=[[U[j][h] if ((j in subset)==(h<b)) else 0 for h in range(d)] for j in ix]
            v=(df16(mat) if ring else det(mat))
            if v:terms.append((sum(1<<(4*j) for j in subset),v))
        for j in ix:done[j]+=1
        low=[max(0,b-d+done[j]) for j in ix]
        nxt={}
        for h,k in terms:
            for code,y in table.items():
                mon=code+h
                if any(not l<=((mon>>(4*j))&15)<=b for j,l in zip(ix,low)):continue
                if ring:nxt[mon]=nxt.get(mon,0)^mul(y,k)
                else:nxt[mon]=nxt.get(mon,0)+y*k
        table={key:v for key,v in nxt.items() if v}
        max_states=max(max_states,len(table))
        assert max_states<350000
    return table.get(sum(b<<(4*j) for j in range(n)),0),max_states


def run():
    rows=json.loads(Path(__file__).with_name("coefficients.json").read_text())
    summary={}; characteristic_two=set(); peak=0
    for a,b,c,ring,k,v in rows:
        got,size=verify_one(a,b,c,ring,k)
        assert got==v and v
        peak=max(peak,size);type_=tuple(sorted((a,b,c)))
        if ring:characteristic_two.add(type_)
        else:summary[type_]=gcd(v,summary.get(type_,0))
    for a,s in ((2,2),(3,2),(2,3),(3,3),(4,3),(5,3)):
        t=tuple(sorted((a,s,s)))
        n=summary[t]
        assert n>0 and n&(n-1)==0 and (n==1 or t in characteristic_two)
    assert (3,3,7) in characteristic_two
    return {"identities":len(rows),"maximum_live_coefficients":peak,
            "integer_gcds":{str(k):v for k,v in summary.items()},
            "characteristic_two":sorted(characteristic_two)}


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
