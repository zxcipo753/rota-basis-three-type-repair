"""Search fixed-column hyperplanes and fixed-row fibres using exact binary ranks."""
import itertools
import json
import random
from collections import Counter, deque
from functools import lru_cache

@lru_cache(maxsize=65536)
def line(values):
    s={0}
    for v in values:
        if v not in s: s.update(x^v for x in tuple(s))
    return sum(1<<u for u in s)

def flat(vs):
    return line(tuple(sorted(set(vs))))

def row_swaps(n):
    return list(itertools.combinations(range(n),2))

def full_flags(rows):
    n=len(rows[0])
    m=1<<n
    # Every common tight flat is spanned by a subset of the first row.
    f=set()
    for t in range(1,m-1):
        subset=[x for i,x in enumerate(rows[0]) if (t>>i)&1]
        h=flat(subset)
        if all(sum((h>>x)&1 for x in row)==len(subset) for row in rows):
            f.add(t)
    return sorted(f)

def classify(a):
    n=len(a); bad=0
    for col in zip(*a):
        h=flat(col)
        size=h.bit_count()
        if size==1<<n: continue
        if bad or size!=1<<(n-1): return -1
        bad=h
    return bad

def audit(a, allowed=None, max_seen=50000, direction="fixed"):
    n=len(a)
    if allowed is None: allowed=[range(n) for row in a]
    moves=[(r,i,j) for r,cs in enumerate(allowed) for i,j in itertools.combinations(cs,2)]
    a=tuple(map(tuple,a))
    h=classify(a)
    assert h>0
    counts=Counter(v for row in a for v in row)
    def load(h): return sum(num for v,num in counts.items() if not (h>>v)&1)
    todo=deque([a]); prev={a:None}; hs={a:h}
    boundary=Counter()
    depth={a:0}
    while todo:
        t=todo.popleft(); old=hs[t]
        for r,i,j in moves:
            row=list(t[r]);row[i],row[j]=row[j],row[i]
            b=t[:r]+(tuple(row),)+t[r+1:]
            if b in prev: continue
            new=classify(b)
            if new<0: continue
            if new==0:
                path=[(r,i,j)]
                while prev[t] is not None:
                    t,m=prev[t]
                    path.append(m)
                return dict(outcome="solved",path=path[::-1],visited=len(prev))
            if direction=="fixed" and new!=old or direction=="noninc" and load(new)>load(old) or direction=="nondec" and load(new)<load(old):
                boundary[(load(old),load(new))]+=1
                continue
            prev[b]=(t,(r,i,j));hs[b]=new;depth[b]=depth[t]+1
            todo.append(b)
            if len(prev)>max_seen: return dict(outcome="cap")
    return dict(outcome="closed",component=len(prev),height=max(depth.values()),boundary=[list(k)+[v] for k,v in sorted(boundary.items())])

def hyperplanes_for_path(rows,moves):
    a=[list(row) for row in rows]
    def stat():
        h=classify(a)
        return None if h==0 else dict(flat=[i for i in range(1,1<<len(a)) if h>>i&1],
                    load=sum(not (h>>v&1) for row in a for v in row))
    out=[stat()]
    for r,i,j in moves:
        a[r][i],a[r][j]=a[r][j],a[r][i]
        out.append(stat())
    return out

def masks(raw):
    rows=[]; holes=[]
    for row in raw:
        n=len(raw); a=[0]*n
        cs,xs=row[:3],row[3:]
        for c,v in zip(cs,xs): a[c]=v
        rows.append(a);holes.append(cs)
    for b in range(3,n):
        used={}
        def augment(r,seen):
            for c in range(n):
                if rows[r][c] or c in seen: continue
                seen.add(c)
                if c not in used or augment(used[c],seen):
                    used[c]=r;return True
            return False
        assert all(augment(r,set()) for r in range(n))
        for c,r in used.items():rows[r][c]=1<<b
    return rows,holes

def raw_witnesses():
    cases={}
    for n in (4,5,6):
        for part in open(f"fibre{n}.txt").read().split("EXAMPLE ")[1:]:
            lines=part.splitlines()
            n,trial,f,code,h,l=map(int,lines[0].split())
            key=f"{n}_{f}"
            if key in cases: continue
            cs=[list(map(int,ln.replace("row","").replace("vals","").split())) for ln in lines[1:n+1]]
            a,holes=masks(cs)
            assert all(flat(row).bit_count()==1<<n for row in a)
            fixed=audit(a,holes)
            assert fixed["outcome"]=="closed"
            runs={d:audit(a,holes,direction=d) for d in ("noninc","nondec","any")}
            answer=runs["any"]; answer["trajectory"]=hyperplanes_for_path(a,answer["path"])
            cases[key]=dict(rows=a,active=holes,proper_common_tight_masks=full_flags(a),
                            fixed=fixed,**runs)
    return cases

def frozen_sample(n,trials,seed):
    rng=random.Random(seed)
    red=[1<<i for i in range(n)]
    distinct=list(range(1,1<<n))
    perms=list(itertools.permutations(red))
    pairs=row_swaps(n)
    tested=0
    mode=Counter()
    for it in range(trials):
        blue=rng.sample(distinct,n)
        while flat(blue).bit_count()!=1<<n:blue=rng.sample(distinct,n)
        # Proper (n-2) by n blue rectangle, changed by random two-symbol cycle switches.
        bv=blue[:];rng.shuffle(bv)
        b=[tuple(bv[(i+j)%n] for j in range(n)) for i in range(n-2)]
        for st in range(n):
            i,j=rng.sample(range(n),2)
            # Relabel columns to randomize the cyclic rectangle.
            b=[tuple(v[j] if c==i else v[i] if c==j else v[c] for c in range(n)) for v in b]
        cols=list(zip(*b)); masksb=[flat(c) for c in cols]
        # Enumerate rank of the two red choices after contraction column by column.
        costs=[{(x,y):n-(flat((*s,x,y)).bit_count().bit_length()-1) for x in red for y in red} for s in cols]
        N=len(perms)
        words={r:i for i,r in enumerate(perms)}
        adj=[[] for _ in perms]
        for i,a in enumerate(perms):
            for c,d in pairs:
                v=list(a);v[c],v[d]=v[d],v[c];adj[i].append(words[tuple(v)])
        costs1=bytearray(N*N)
        q=[]
        for i,a in enumerate(perms):
            for j,bb in enumerate(perms):
                cost=sum(cs[x,y] for cs,x,y in zip(costs,a,bb))
                if cost==0:q.append(i*N+j)
                elif cost==1:costs1[i*N+j]=1;tested+=1
        for z in q:
            i,j=divmod(z,N)
            for nb in [a*N+j for a in adj[i]]+[i*N+v for v in adj[j]]:
                if costs1[nb]:
                    costs1[nb]=0;q.append(nb)
        if 1 in costs1:
            i,j=divmod(costs1.index(1),N)
            return dict(trial=it,rows=[perms[i],perms[j],*b],red=red,blue=blue,tested=tested)
        mode["loop_present" if any((v>>x)&1 for v in masksb for x in red) else "loop_free"]+=1
    return dict(tested=tested,instances=trials,modes=mode,traps=0)

if __name__=="__main__":
    import sys
    if sys.argv[1]=="fibres": result=raw_witnesses()
    else: result=frozen_sample(*map(int,sys.argv[1:]))
    print(json.dumps(result,indent=2))
