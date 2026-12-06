"""Independently check the last-row certificates and the arithmetic reductions."""
import itertools
import json
import math
from pathlib import Path
from dynamic import binary_rank, defect, marked_repair, swapped

DATA=Path(__file__).resolve().parent/"data"


def prefix_check():
    n=5;perms=list(itertools.permutations(range(n))); axes=tuple(1<<i for i in range(n))
    covered=set();reps=0
    for line in (DATA/"blind_prefix.txt").read_text().splitlines():
        if not line.startswith("w "):continue
        nums=list(map(int,line.split()[1:]));assert len(nums)==25
        B,P,R,S,H=[tuple(nums[j:j+n]) for j in range(0,25,n)]
        assert tuple(sorted(B))==B and B not in covered and binary_rank(B)==n
        for t in [P,R,S]:assert tuple(sorted(t))==tuple(range(n))
        assert binary_rank(H)==n
        for col,h in enumerate(H):
            vectors=(axes[col],axes[P[col]],B[R[col]],B[S[col]])
            assert binary_rank(vectors)==4 and all((x&h).bit_count()%2==0 for x in vectors)
        reps+=1
        for t in perms:
            image=tuple(sorted(sum(1<<t[i] for i in range(n) if v&(1<<i)) for v in B))
            covered.add(image)
    all_bases={b for b in itertools.combinations(range(1,32),5) if binary_rank(b)==5}
    assert covered==all_bases and len(covered)==83328 and reps==885
    # Rank three needs only one copy of each of the two known bases.
    small=0
    for b in itertools.combinations(range(1,8),3):
        if binary_rank(b)!=3:continue
        for p in itertools.permutations(b):
            normals=[]
            for i,v in enumerate(p):
                hs=[h for h in range(1,8) if not(h & (1<<i)) and (v&h).bit_count()%2==0]
                if len(hs)!=1:break
                normals.extend(hs)
            if len(normals)==3 and binary_rank(normals)==3:break
        else:raise AssertionError(("no rank-three prefix",b))
        small+=1
    assert small==28
    return dict(rank3_bases=small,rank5_orbits=reps,rank5_distinct_bases=len(all_bases))


def arithmetic():
    tested=0
    for c in range(1,8):
        for a0 in range(1,60):
            for b0 in range(1,60):
                a,b=a0*c,b0*c;g=math.gcd(a0+1,b0+1)
                while a and b and a!=b:
                    if a<b:a,b=b,a
                    assert a>=b+c
                    a-=b+c
                if a*b==0:assert g==1
                else:assert a==b==(g-1)*c
                tested+=1
    return tested


def graphic_flat_family():
    sizes=[]
    for n in (5,7,9,11,13):
        full=(1<<n)-1
        B=tuple(3<<i for i in range(n-1))+(full,)
        assert binary_rank(B)==n
        for s in range(1,full):
            assert sum(not(x&~s) for x in B)<s.bit_count()
        bad_pairs=sum(any(not(x&((1<<i)|(1<<j))) for x in B)
                      for i,j in itertools.combinations(range(n),2))
        if n>=7:assert bad_pairs==n*(n-1)//2
        sizes.append((n,bad_pairs))
    return sizes


def marked_certificate():
    a=tuple(map(tuple,json.loads((DATA/"marked4.json").read_text())["rows"]))
    assert all(binary_rank(row)==4 for row in a) and defect(a)==(1,3)
    assert marked_repair(a) is None
    path=marked_repair(a,True)
    assert path is not None and len(path)==2
    cur=a
    for r,i,j in path:cur=swapped(cur,r,i,j)
    assert defect(cur)[0]==0
    # All binary rank-three two-type inputs, normalizing one whole row.
    perms=list(itertools.permutations(range(3))); unit=(1,2,4)
    starts=0
    for b in itertools.combinations(range(1,8),3):
        if binary_rank(b)!=3:continue
        for p,q in itertools.product(perms,repeat=2):
            arr=(unit,tuple(unit[i] for i in p),tuple(b[i] for i in q))
            if defect(arr)[0]==1:
                assert marked_repair(arr) is not None
                starts+=1
    return dict(rank3_two_type_states=starts,rank4_strict=None,rank4_final_return=path)


if __name__=="__main__":
    print(json.dumps(dict(prefix=prefix_check(),euclidean=arithmetic(),odd_trees=graphic_flat_family(),
                          marked=marked_certificate()),indent=2))

