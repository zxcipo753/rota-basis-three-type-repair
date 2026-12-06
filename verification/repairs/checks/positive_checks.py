"""Construct matroid partition witnesses and replay target-directed L1 repairs.

The finite routines use an exact rank oracle. All bounds in the report have
separate proofs; the samples exercise overlapping row values and contractions.
"""
import itertools
import json
import random
from collections import Counter
from certificates import flat

def brank(xs):
    return flat(xs).bit_count().bit_length()-1

def vrank(xs):
    from vamos_search import RANK
    return RANK[sum(1<<v for v in set(xs))]

def partitions(row,anchor,blocks,rank):
    blocks=list(map(tuple,blocks))
    def find(i,left,parts):
        if i==len(blocks):return parts if not left else None
        j=blocks[i]; fixed=tuple(v for v in anchor if v not in j)
        for subset in itertools.combinations(left,len(j)):
            if rank(fixed+subset)!=len(anchor):continue
            ans=find(i+1,tuple(v for v in left if v not in subset),parts+[subset])
            if ans is not None:return ans
        return None
    out=find(0,tuple(row),[])
    assert out is not None
    return out

def match_rows(column_sets,labels,k):
    # k-regular simple incidence graph for copies of a single row basis.
    n=len(labels); avail=[set(s) for s in column_sets]
    assert all(len(s)==k for s in avail) and all(sum(x in s for s in avail)==k for x in labels)
    out=[]
    for _ in range(k):
        matched={}
        def aug(x,seen):
            for c,s in enumerate(avail):
                if x not in s or c in seen:continue
                seen.add(c)
                if c not in matched or aug(matched[c],seen):
                    matched[c]=x;return True
            return False
        assert all(aug(x,set()) for x in labels)
        out.append(tuple(matched[c] for c in range(n)))
        for c,x in matched.items():avail[c].remove(x)
    return out

def frozen_completion(base,blue,rank,k):
    n=len(base); q=len(blue)
    cs=list(zip(*blue))
    assert all(len(set(c))==q and rank(c)==q for c in cs)
    candidates=[[s for s in itertools.combinations(base,k) if rank(tuple(c)+s)==n] for c in cs]
    order=sorted(range(n),key=lambda c:len(candidates[c]))
    rem=Counter({x:k for x in base});selected=[None]*n
    def place(i):
        if i==n:return True
        c=order[i]
        for s in candidates[c]:
            if any(rem[x]==0 for x in s):continue
            rem.subtract(s);selected[c]=s
            if place(i+1):return True
            rem.update(s)
        return False
    assert place(0)
    return match_rows(selected,base,k)

def small_RBC(rows,rank):
    n=len(rows);out=[]
    def extend(i):
        if i==n:return True
        for p in ([tuple(rows[i])] if i==0 else itertools.permutations(rows[i])):
            if all(rank(tuple(r[c] for r in out)+(p[c],))==i+1 for c in range(n)):
                out.append(p)
                if extend(i+1):return True
                out.pop()
        return False
    assert extend(0)
    return out

def block_construction(anchor,others,sizes,rank):
    n=len(anchor);t=len(others);blocks=[];j=0
    for s in sizes:blocks.append(tuple(anchor[j:j+s]));j+=s
    assert j==n and all(len(b)>=t for b in blocks)
    distinct={tuple(b) for b in others}
    parts={b:partitions(b,anchor,blocks,rank) for b in distinct}
    normal=[];exceptional=[[] for _ in others]
    for j,block in enumerate(blocks):
        fixed=tuple(x for x in anchor if x not in block);s=len(block)
        def minor(xs):return rank(fixed+tuple(xs))-len(fixed)
        small=[block]*(s-t)+[parts[tuple(x)][j] for x in others]
        smalltypes=list(dict.fromkeys(small))
        if len(smalltypes)==2:
            a,b=smalltypes;k=small.count(a);q=s-k
            blue=[b[r:]+b[:r] for r in range(q)]
            red=frozen_completion(a,blue,minor,k)
            data={a:iter(red),b:iter(blue)}
            tab=[next(data[v]) for v in small]
        else:tab=small_RBC(small,minor)
        for c in range(s):normal.append(fixed+tuple(tab[h][c] for h in range(s-t)))
        for h in range(t):exceptional[h].extend(tab[s-t+h])
    ans=match_rows(normal,anchor,n-t)+exceptional
    assert all(set(x)==set(y) for x,y in zip(ans,[anchor]*(n-t)+others))
    assert all(rank(c)==n for c in zip(*ans))
    return ans

def repair(a,target,rows,rank):
    a=[list(r) for r in a];n=len(a);moves=[]
    while True:
        bad=[c for c,col in enumerate(zip(*a)) if rank(col)<n]
        if not bad:return moves
        assert len(bad)==1
        c=bad[0];col=tuple(row[c] for row in a)
        assert rank(col)==n-1
        r=next(i for i in rows if rank(col+(target[i][c],))==n)
        j=a[r].index(target[r][c]);a[r][j],a[r][c]=a[r][c],a[r][j]
        assert rank(tuple(rr[c] for rr in a))==n
        moves.append((r,c,j));assert len(moves)<=len(rows)*(n-1)

def check():
    rng=random.Random(621206);out={}
    for n,sizes,counts in [(5,[2,3],[1,1]),(6,[3,3],[2,1]),(8,[4,4],[2,2]),(9,[3,3,3],[2,1]),(7,[3,4],[1,1,1])]:
        anchor=tuple(1<<i for i in range(n));tested=0
        for _ in range(8):
            others=[]
            for k in counts:
                while True:
                    b=tuple(rng.sample(range(1,1<<n),n))
                    if brank(b)==n:break
                others += [b]*k
            block_construction(anchor,others,sizes,brank);tested+=1
        out[f"block_rank{n}"]=tested
    from vamos_search import BASES
    vb=[tuple(v.bit_length()-1 for v in b) for b in BASES]
    for _ in range(50):
        a,x,y=rng.sample(vb,3);block_construction(a,[x,y],[2,2],vrank)
    out["vamos_block_rank4"]=50
    for n in (4,6,8):
        d=tuple(1<<i for i in range(n));b=tuple(((1<<n)-1)^x for x in d)
        blue=[d[i:]+d[:i] for i in range(n-2)]
        target=frozen_completion(b,blue,brank,2)+blue
        found=0;mx=0
        for z in range(40000):
            a=[tuple(rng.sample(b,n)),tuple(rng.sample(b,n)),*blue]
            if sum(n-brank(c) for c in zip(*a))!=1:continue
            moves=repair(a,target,range(2),brank);mx=max(mx,len(moves));found+=1
            if found==45:break
        assert found
        out[f"binary_rank{n}_fixed_blue"]=dict(D1=found,longest_target_repair=mx)
    # The eight elements of V8 do not supply 16 disjoint cells. Use a rank-four
    # sparse paving occurrence matroid on 16 distinct entries for this test.
    anchor=tuple(tuple(range(4*i,4*i+4)) for i in range(4))
    targets=tuple(tuple(r[(j+i)%4] for j in range(4)) for i,r in enumerate(anchor))
    forbidden=set()
    for t in itertools.product(*anchor):
        s=frozenset(t)
        if s in map(frozenset,zip(*targets)):continue
        if all(len(s&f)<=2 for f in forbidden):forbidden.add(s)
    def paving(xs):
        s=frozenset(xs);return min(4,len(s))-int(s in forbidden)
    cnt=0;mx=0
    for _ in range(3000):
        a=[rng.sample(row,4) for row in anchor]
        if sum(4-paving(col) for col in zip(*a))==1:
            cnt+=1;mx=max(mx,len(repair(a,targets,range(4),paving)))
    out["paving_disjoint"]=dict(forbidden=len(forbidden),D1=cnt,longest_target_repair=mx)
    return out

if __name__=="__main__":print(json.dumps(check(),indent=2))
