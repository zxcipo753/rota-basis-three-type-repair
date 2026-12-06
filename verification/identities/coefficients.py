"""Cyclic incidence graphs and compact, platform-independent coefficient certificates."""
from itertools import combinations
from math import gcd
from pathlib import Path
import json
from mixed import coefficient
from extension import evaluate
from matrix_checks import Field


def inputs(a,b,c,seed,ring):
    n=a+b+c
    N=[tuple((i+j)%n for j in range(b+c)) for i in range(n)]
    state=seed+1
    def entry():
        nonlocal state
        state=(16807*state)%2147483647
        return state%3-1 if ring==0 else state%16
    U=[[entry() for j in range(b+c)] for i in range(n)]
    return N,U


def discover():
    f=Field(16); out=[]
    for a,b,c in [(2,2,2),(3,2,2),(2,3,3),(3,3,3),(4,3,3),(5,3,3)]:
        best=0; pieces=[]
        for seed in range(180):
            N,U=inputs(a,b,c,seed,0);v=coefficient(N,U,b)
            if v:pieces.append((seed,v))
            best=gcd(best,v)
            if best and (best&(best-1)==0):break
        if not best or best&(best-1):raise ValueError((a,b,c,best))
        choice=next(o for i in range(1,len(pieces)+1) for o in combinations(pieces,i) if gcd(*(k[1] for k in o))==best)
        print(a,b,c,'Z',choice,flush=True)
        out.extend([[a,b,c,0,k,v] for k,v in choice])
        if best!=1:
            u,v,w=(3,2,3) if (a,b,c)==(2,3,3) else (a,b,c)
            for seed in range(40):
                N,U=inputs(u,v,w,seed,16);value=evaluate(N,U,v,f)
                if value:break
            assert value
            print(u,v,w,'GF16',seed,value,flush=True)
            out.append([u,v,w,16,seed,value])
    for seed in range(15):
        N,U=inputs(7,3,3,seed,16);v=evaluate(N,U,3,f)
        if v:break
    assert v
    out.append([7,3,3,16,seed,v])
    print(out,flush=True)
    return out


def check():
    records=json.loads(Path(__file__).with_name("coefficients.json").read_text())
    field=Field(16)
    for a,b,c,ring,seed,value in records:
        N,U=inputs(a,b,c,seed,ring)
        actual=evaluate(N,U,b,field) if ring else coefficient(N,U,b)
        assert actual==value
    return {"cyclic_certificates":len(records)}


if __name__=="__main__":
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--discover",action="store_true")
    opts=ap.parse_args()
    if opts.discover:
        records=discover()
        print(json.dumps(records,separators=(",",":")))
    else:
        print(json.dumps(check()))
