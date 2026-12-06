"""Independent finite certificates. Graphic ranks come from connected components."""
from collections import Counter,deque
import itertools
import json
import os
import sys

def read(path):
    with open(path) as f:return json.load(f)

def edges(v,n,static=False):
    if static and v in (8,16,32,24,48,56):
        return {8:(0,4),16:(4,5),32:(5,6),24:(0,5),48:(4,6),56:(0,6)}[v]
    ends=[i+1 for i in range(n) if (v>>i)&1]
    assert len(ends) in (1,2)
    return (0,ends[0]) if len(ends)==1 else tuple(ends)

def rankfun(n,static=False):
    def rank(xs):
        parent=list(range(n+1));ans=0
        def root(u):
            while parent[u]!=u:u=parent[u]
            return u
        for x in xs:
            u,v=edges(x,n,static);u,v=root(u),root(v)
            if u!=v:parent[u]=v;ans+=1
        return ans
    return rank

def state(a,rank,ground):
    n=len(a);rs=[rank(c) for c in zip(*a)];d=sum(n-r for r in rs)
    if d!=1:return d,None
    c=rs.index(n-1);col=tuple(t[c] for t in a)
    return 1,frozenset(v for v in ground if rank(col+(v,))==n-1)

def swapped(a,r,i,j):
    row=list(a[r]);row[i],row[j]=row[j],row[i]
    return a[:r]+(tuple(row),)+a[r+1:]

def distances(a,rank,moves,freeze_h=False):
    a=tuple(map(tuple,a));ground=set(v for row in a for v in row)
    d,H=state(a,rank,ground);assert d==1
    queue=deque([(a,[])]);seen={a}
    while queue:
        t,p=queue.popleft()
        for m in moves:
            b=swapped(t,*m)
            if b in seen:continue
            v,g=state(b,rank,ground)
            if v==0:return len(p)+1,p+[m]
            if v==1 and (not freeze_h or g==H):
                seen.add(b);queue.append((b,p+[m]))
    return None,len(seen)

def steps(n):
    return [(r,i,j) for r in range(n) for i,j in itertools.combinations(range(n),2)]

def graphic(w,mode):
    a=tuple(map(tuple,w["rows"]));n=len(a);rank=rankfun(n)
    ground=set(x for row in a for x in row);assert all(rank(row)==n for row in a)
    # Check every flat spanned by part of the first basis.
    tight=[]
    for sz in range(1,n):
        for sub in itertools.combinations(a[0],sz):
            f={x for x in ground if rank(sub+(x,))==sz}
            if all(sum(x in f for x in row)==sz for row in a):tight.append(sub)
    assert not tight
    d,H=state(a,rank,ground);assert d==1
    load=lambda t,h:tuple(sorted(sum(x not in h for x in col) for col in zip(*t)))
    start=load(a,H);legal=[]
    for m in steps(n):
        b=swapped(a,*m);d,h=state(b,rank,ground)
        if d>=2:continue
        assert d==1 and h!=H
        legal.append((m,load(b,h)))
    got=Counter(sum(s) for _,s in legal)
    assert got==dict(w["transition_loads"]) and sum(start)==w["initial"]
    mu=lambda s:min(x for x in s if x>=2)
    for _,s in legal:
        if mode=="rise":assert sum(s)>sum(start)
        if mode=="fall":assert sum(s)<sum(start)
        if mode=="minrise":assert mu(s)>mu(start)
        if mode=="minfall":assert mu(s)<mu(start)
        if mode=="profile":assert s==start
        if mode=="equal":assert sum(s)==sum(start)
    path=(w.get("unrestricted") or w["repair"])["path"]
    b=a
    for i,m in enumerate(path):
        b=swapped(b,*m);assert state(b,rank,ground)[0]==(0 if i==len(path)-1 else 1)
    exact,_=distances(a,rank,steps(n));assert exact==len(path)
    return dict(outside_counts=start,legal_first_moves=legal,shortest=exact)

def verify_static():
    w=read("static_path.json");a=tuple(map(tuple,w["rows"]));n=len(a);rank=rankfun(n,True)
    ground={v for row in a for v in row};assert len({frozenset(row) for row in a})==2
    assert all(rank(row)==n for row in a)
    d,H=state(a,rank,ground);assert d==1
    beta=w["bad"]; roots=[(r,beta) for r in range(n) if rank(tuple(a[i][beta] for i in range(n) if i!=r))==n-1]
    targets=[next(c for c,v in enumerate(row) if v not in H) for row in a]
    assert all(sum(v not in H for v in row)==1 for row in a)
    def all_shortest(simple_columns):
        queue=deque(([v],()) for v in roots);solutions=[];best=None
        while queue:
            p,cs=queue.popleft()
            if best and len(p)>best:break
            r,c=p[-1];j=targets[r]
            if simple_columns and j in cs:continue
            if targets.count(j)>1:
                best=len(p);solutions.append(p);continue
            rows=[i for i in range(n) if a[i][j] in H]
            for i in rows:
                rest=tuple(a[s][j] for s in rows if s!=i)
                if rank(rest+(a[r][c],))==n-1 and (i,j) not in p:
                    queue.append((p+[(i,j)],cs+(j,)))
        return best,solutions
    l,paths=all_shortest(False);ds,ss=all_shortest(True)
    assert l==4 and len(paths)==1 and ds==5 and paths[0]==list(map(tuple,w["all_shortest"][0]))
    for p,exp in [(paths[0],[1,1,2,2]),(list(map(tuple,w["one_distinct_path"])),[1,1,1,1,0])]:
        b=a
        for (r,c),e in zip(p,exp):
            b=swapped(b,r,c,targets[r]);assert state(b,rank,ground)[0]==e
    return dict(shortest=l,shortest_paths=len(paths),column_simple_shortest=ds)

def verify_vamos(n):
    w=read(f"vamos{n}_full.json")["witness"];a=w["rows"];r=n-4
    # The complement of the cyclic four-slot mask splits into shift matchings.
    a=tuple(tuple(x if x is not None else 8+(c-i-4)%n for c,x in enumerate(row)) for i,row in enumerate(a))
    assert set(v for row in a for v in row)==set(range(8+r))
    forbid={frozenset(a+b) for a,b in itertools.combinations(((0,1),(2,3),(4,5),(6,7)),2) if a!=(4,5)}
    def rank(xs):
        s=set(xs);core=frozenset(v for v in s if v<8)
        return len(s-core)+min(4,len(core))-int(core in forbid)
    assert len(forbid)==5 and all(rank(row)==n for row in a)
    # Even exchanges involving added coloops are included.
    d,sz=distances(a,rank,steps(n),True);l,p=distances(a,rank,steps(n))
    assert d is None and sz==w["fixed"]["component"] and l==w["unrestricted"]["distance"]
    b=a;ground=set(range(8+r))
    for i,m in enumerate(w["unrestricted"]["path"]):
        b=swapped(b,*m);assert state(b,rank,ground)[0]==(0 if i+1==l else 1)
    return dict(fixed_component=sz,shortest=l,all_ground_elements=True)

def sharp(n,directory):
    lines=open(f"catalogue{n}.txt").read().splitlines()
    fields=next(l for l in reversed(lines) if l.startswith("NEW_MAX ")).split()
    bound,idx,t=map(int,(fields[1],fields[3],fields[5]));masks=list(map(int,fields[7:]))
    g=9 if n==3 else 8
    rankline=open(os.path.join(directory,f"rank{n}_on{g}.txt")).read().splitlines()[idx-1]
    def rank(xs):return int(rankline[sum(1<<v for v in set(xs))])
    perms=list(itertools.permutations(range(n)));rows=[]
    for r,m in enumerate(masks):
        b=[i for i in range(g) if m>>i&1];p=perms[0] if r==0 else perms[t%len(perms)]
        rows.append(tuple(b[j] for j in p))
        if r:t//=len(perms)
    actual,path=distances(rows,rank,steps(n));assert actual==bound
    return dict(rankline=rankline,rows=rows,exact_distance=actual,path=path)

def binary_rank(xs):
    space={0}
    for v in xs:
        space.update(x^v for x in tuple(space))
    return len(space).bit_length()-1

def frozen_examples():
    out={}
    for n in (4,5):
        if n==4:
            a=((1,2,4,8),(4,8,2,1),(8,1,3,4),(1,4,8,3))
        else:
            with open("binary5.txt") as f:
                a=tuple(tuple(map(int,l.split()[1:])) for l in f if l.startswith("row"))
        assert len(a)==n and all(binary_rank(row)==n for row in a)
        assert all(len(set(col[:2]))==2 and len(set(col[2:]))==n-2 for col in zip(*a))
        if n==5:
            for s in range(1,n):
                for sub in itertools.combinations(a[0],s):
                    assert any(sum(binary_rank(sub+(x,))==s for x in row)!=s for row in a)
        cases=[]
        for block in ([0,2] if n==4 else [0]):
            moves=[m for m in steps(n) if m[0] in (block,block+1)]
            length,size=distances(a,binary_rank,moves)
            assert length is None and size==(4 if n==4 else 8)
            base=a[block];count=0;ground=set(v for row in a for v in row)
            for r in itertools.permutations(base):
                for s in itertools.permutations(base):
                    b=a[:block]+(r,s)+a[block+2:]
                    count+=state(b,binary_rank,ground)[0]==0
            assert count==(2 if n==4 else 20)
            cases.append(dict(first_free_row=block,component=size,global_zeros=count))
        free,path=distances(a,binary_rank,steps(n))
        assert free==(2 if n==4 else 1)
        out[str(n)]=dict(rows=a,frozen=cases,distance=free,path=path)
    return out

if __name__=="__main__":
    results={}
    for n,m in ((5,"rise"),(5,"fall"),(5,"minrise"),(5,"minfall"),(5,"profile"),(6,"rise"),(6,"fall")):
        results[f"graphic{n}_{m}"]=graphic(read(f"graphic{n}_{m}.json")["witness"],m)
    results["graphic_equal"]=graphic(read("load_cycle.json")["witnesses"][0],"equal")
    results["static"]=verify_static()
    for n in (5,6):results[f"vamos{n}"]=verify_vamos(n)
    for n in (3,4):results[f"sharp{n}"]=sharp(n,sys.argv[1])
    results["frozen_examples"]=frozen_examples()
    print(json.dumps(results,indent=2))
