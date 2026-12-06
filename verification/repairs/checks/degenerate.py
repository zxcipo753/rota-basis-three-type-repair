"""Constructive tests of the one exceptional coordinate-pair theorem.

Binary examples are stored as full five-, six- or seven-bit vectors. At
every exchange the complete columns are ranked by Gaussian elimination.
"""
import itertools
import json
import random
from collections import Counter
from dynamic import binary_rank, defect, swapped
from positive_checks import match_rows


def basis(n):
    full=(1<<n)-1
    axes=tuple(1<<i for i in range(n))
    other=(full,full^3)+tuple(full^(1<<i) for i in range(n) if i not in (0,2))
    assert binary_rank(other)==n
    return axes,other


def missing(rows):
    n=len(rows)
    return [((1<<n)-1)^sum(set(row[j] for row in rows[2:])) for j in range(n)]


def target(rows):
    n=len(rows); B=tuple(sorted(rows[0])); m=missing(rows)
    assert all(x.bit_count()==2 for x in m)
    choices=[]
    for pair in m:
        choices.append([(x,y) for x in B for y in B
                        if (x&pair) and (y&pair) and (x&pair)!=(y&pair)])
    order=sorted(range(n),key=lambda j:len(choices[j]))
    p=[0]*n; q=[0]*n
    def visit(k, used, other):
        if k==n:return True
        j=order[k]
        for x,y in choices[j]:
            if x not in used and y not in other:
                p[j],q[j]=x,y
                if visit(k+1,used|{x},other|{y}):
                    return True
        return False
    assert visit(0,set(),set())
    assert defect((tuple(p),tuple(q))+rows[2:])[0]==0
    return [p,q]


def fixable(rows,j,T):
    n=len(rows)
    for r in range(2):
        col=[rows[i][j] for i in range(n)]
        col[r]=T[r][j]
        if binary_rank(col)==n:return r
    return None


def target_cycle(T,j):
    # Follow a first-row target label to its second-row position.
    cycle=[]
    while j not in cycle:
        cycle.append(j);j=T[1].index(T[0][j])
    assert j==cycle[0]
    return cycle


def push_duplicate(rows,bad,p,h,skip=None):
    # All arcs use majority rows. The path returns multisets at interior columns.
    outgoing={}
    for i,row in enumerate(rows[2:],2):
        src,dst=row.index(p),row.index(h)
        outgoing.setdefault(src,[]).append((i,src,dst))
    paths=[]
    for arc in outgoing[bad]:
        path=[arc]
        while outgoing.get(path[-1][2]):
            need=outgoing[path[-1][2]]
            assert len(need)==1 and need[0] not in path
            path.append(need[0])
        if skip is None or all(v!=skip for _,_,v in path):
            paths.append(path)
    assert paths
    return min(paths,key=len)


def solve(start, preferred=None):
    rows=tuple(map(tuple,start)); n=len(rows); counts=Counter(); steps=[]
    assert defect(rows)[0]==1
    def move(r,i,j,phase):
        nonlocal rows
        rows=swapped(rows,r,i,j)
        assert defect(rows)[0]<=1
        steps.append((r,i,j));counts[phase]+=1
    _,beta=defect(rows)
    ys=[r[beta] for r in rows[2:]]
    if len(set(ys))<n-2:
        p=next(x for x in ys if ys.count(x)==2)
        col=tuple(row[beta] for row in rows)
        h=next(x for x in rows[2] if binary_rank(col+(x,))==n)
        for r,i,j in push_duplicate(rows,beta,p,h):
            move(r,i,j,"initial_cleanup")
            if not defect(rows)[0]:return steps,counts
    T=target(rows) if preferred is None else [list(r) for r in preferred]
    assert defect(tuple(map(tuple,T))+rows[2:])[0]==0
    flipped=set()
    while defect(rows)[0]:
        d,j=defect(rows);m=missing(rows)
        assert d==1 and all(x.bit_count()==2 for x in m)
        vulnerable=[c for c,P in enumerate(m) if any((x&P)==0 for x in rows[0])]
        r=fixable(rows,j,T)
        if r is None and len(vulnerable)==2:
            assert m[j]==3 and all(m[c]==3 for c in vulnerable)
            col=tuple(row[j] for row in rows)
            removed=next(i for i in range(2,n) if binary_rank(col[:i]+col[i+1:])==n-1)
            h=next(x for x in (1,2) if binary_rank(col+(x,))==n)
            w=rows[removed][j]; other=rows[removed].index(h)
            move(removed,j,other,"open_double_edge")
            if defect(rows)[0]==0:break
            if sum(row[other]==w for row in rows[2:])==2:
                for row,i,c in push_duplicate(rows,other,w,h,skip=j):
                    move(row,i,c,"avoid_reverse_arc")
                    if defect(rows)[0]==0:break
            if defect(rows)[0]==0:break
            assert sum(P==3 for P in missing(rows))<=1
            T=target(rows);flipped.clear()
            continue
        if r is None:
            cycle=target_cycle(T,j)
            assert j in vulnerable and len(set(cycle)&set(vulnerable))==1
            assert set(cycle).isdisjoint(flipped)
            for c in cycle:T[0][c],T[1][c]=T[1][c],T[0][c]
            flipped.update(cycle);counts["cycle_reorientation"]+=1
            r=fixable(rows,j,T);assert r is not None
        donor=rows[r].index(T[r][j])
        move(r,j,donor,"target_swap")
    assert len(steps)<=((n-2)//2)+7*n-8
    return steps,counts


def example(n,rng):
    axes,B=basis(n)
    # A doubled edge {0,1} and a cycle on the other coordinates.
    pairs=[3,3]+[(1<<i)|(1<<(2+(i-1)%(n-2))) for i in range(2,n)]
    avail=[set(axes)-{x for x in axes if x&P} for P in pairs]
    blue=tuple(tuple(r) for r in match_rows(avail,axes,n-2))
    stub=(B,B)+blue
    T=target(stub)
    starts=[]
    for r in range(2):
        pos=T[r].index(((1<<n)-1)^3)
        for j in (0,1):
            changed=swapped(tuple(map(tuple,T))+blue,r,pos,j)
            if defect(changed)[0]==1:
                starts.append((changed,j))
    cases=[]
    for start,j in starts:
        for orientation in (False,True):
            pref=[list(r) for r in T]
            if orientation:
                for c in target_cycle(pref,j):pref[0][c],pref[1][c]=pref[1][c],pref[0][c]
            path,counts=solve(start,pref)
            cases.append((start,pref,path,counts))
    # Mildly perturb a true decomposition so near states include major-row repeats.
    a=tuple(map(tuple,T))+blue
    for _ in range(400):
        r=rng.randrange(n);i,j=rng.sample(range(n),2);u=swapped(a,r,i,j)
        dd=defect(u)[0]
        if dd==1:
            path,counts=solve(u)
            cases.append((u,None,path,counts))
        if dd<=1:a=u
    return cases


def check():
    rng=random.Random(612063)
    res={};totals=Counter();example_record=None
    for n in (4,5,6,7):
        axes,B=basis(n)
        assert [m for m in range(1,1<<n) if m.bit_count()==2 and any((x&m)==0 for x in B)]==[3]
        assert all(sum((x & ~s)==0 for x in B)<s.bit_count() for s in range(1,(1<<n)-1))
        cases=example(n,rng);counts=Counter()
        for start,pref,path,used in cases:
            counts.update(used)
            if used["avoid_reverse_arc"] and example_record is None:
                example_record=dict(n=n,rows=start,initial_target=pref,swaps=path,phases=used)
        totals.update(counts)
        res[n]=dict(starts=len(cases),longest=max(len(c[2]) for c in cases),phases=counts)
    assert all(totals[k] for k in ("open_double_edge","avoid_reverse_arc","initial_cleanup","cycle_reorientation"))
    return dict(ranks=res,protected_path_example=example_record)


if __name__=="__main__":
    print(json.dumps(check(),indent=2))

