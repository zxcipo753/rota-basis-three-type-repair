"""Vamos plus coloops, search deficit-one states and audit all admissible moves."""
from collections import Counter, deque
import itertools
import json
import random

CIRCUITS={15,51,195,60,204}  # unions AB, AC, AD, BC, BD
RANK=[min(4,m.bit_count())-int(m in CIRCUITS) for m in range(256)]
CLOSURE=[sum(1<<e for e in range(8) if RANK[m|(1<<e)]==RANK[m]) for m in range(256)]
BASES=[tuple(1<<e for e in range(8) if (m>>e)&1) for m in range(256) if RANK[m]==4 and m.bit_count()==4]

def mask(col):
    z=0
    for v in col:z|=v
    return z

def component(a,active,limit,mode):
    n=len(a)
    move=[(r,i,j) for r,cs in enumerate(active) for i,j in itertools.combinations(cs,2)]
    ms=[mask(c) for c in zip(*a)]; costs=[4-RANK[m] for m in ms]
    assert sum(costs)==1
    H=CLOSURE[ms[costs.index(1)]]
    def load(h):return sum(1 for row in a for v in row if v and not h&v)
    origin=tuple(map(tuple,a));q=deque([(origin,ms,costs,H)])
    prev={origin:None};boundary=Counter()
    while q:
        st,cm,ds,old=q.popleft()
        for r,i,j in move:
            row=list(st[r]);row[i],row[j]=row[j],row[i]
            t=st[:r]+(tuple(row),)+st[r+1:]
            if t in prev:continue
            x=mask(rr[i] for rr in t);y=mask(rr[j] for rr in t)
            d1=4-RANK[x];d2=4-RANK[y]
            total=1-ds[i]-ds[j]+d1+d2
            if total>1:continue
            if not total:
                path=[(r,i,j)]
                while prev[st] is not None:
                    st,m=prev[st];path.append(m)
                return dict(outcome="solved",path=path[::-1],distance=len(path))
            new=CLOSURE[x] if d1 else CLOSURE[y] if d2 else old
            if mode=="fixed" and new!=old:
                boundary[(load(old),load(new))]+=1;continue
            newm=cm.copy();newm[i],newm[j]=x,y
            newd=ds.copy();newd[i],newd[j]=d1,d2
            q.append((t,newm,newd,new));prev[t]=(st,(r,i,j))
            if len(prev)>limit:return dict(outcome="cap")
    return dict(outcome="closed",component=len(prev),boundary=[list(p)+[v] for p,v in sorted(boundary.items())])

def sample(n,needed,seed):
    rng=random.Random(seed)
    cols=list(range(n));stats=Counter();hard=None
    while stats["D1"]<needed:
        rng.shuffle(cols)
        active=[tuple(cols[(r+i)%n] for i in range(4)) for r in range(n)]
        a=[[0]*n for r in range(n)]
        for r,cs in enumerate(active):
            vs=list(rng.choice(BASES));rng.shuffle(vs)
            for c,v in zip(cs,vs):a[r][c]=v
        ms=[mask(c) for c in zip(*a)]
        if sum(4-RANK[m] for m in ms)!=1:continue
        tight=[f for f in range(1,255) if CLOSURE[f]==f and all((f&mask(row)).bit_count()==RANK[f] for row in a)]
        if tight:continue
        stats["D1"]+=1
        fixed=component(a,active,300,"fixed")
        stats[fixed["outcome"]]+=1
        if fixed["outcome"]=="closed":
            anypath=component(a,active,10000,"any")
            if anypath["outcome"]=="solved" and (not hard or anypath["distance"]>hard["unrestricted"]["distance"]):
                hard=dict(rows=[[(v.bit_length()-1 if v else None) for v in row] for row in a],fixed=fixed,unrestricted=anypath)
    return dict(n=n,seed=seed,stats=stats,witness=hard)

if __name__=="__main__":
    import sys
    print(json.dumps(sample(*map(int,sys.argv[1:])),indent=2))
