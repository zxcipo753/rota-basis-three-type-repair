"""Weak descent of unordered target distance, with two-type rank-four witnesses."""
from itertools import permutations
from collections import Counter
import json
from switches import rank, deficit, swap, push


def sets(rows):
    return tuple(frozenset(c) for c in zip(*rows[2:]))


def distance(st, goal):
    return sum(len(s-t) for s,t in zip(sets(st),goal))


def openings(rows, target):
    n = len(rows)
    T = sets(target)
    d = deficit(rows)[1]
    col = [r[d] for r in rows]
    delta = distance(rows,T)
    out = []
    for r in range(2,n):
        w = rows[r][d]
        if w in T[d] or rank(col[:r]+col[r+1:]) != n-1:
            continue
        for h in sorted(T[d]-sets(rows)[d]):
            if rank(col+[h]) < n:
                continue
            j = rows[r].index(h)
            steps = [(r,d,j)]
            t = swap(rows,*steps[0])
            if deficit(t)[0] and sum(row[j]==w for row in t[2:]) == 2:
                for step in push(t,j,w,h,protect=d):
                    t = swap(t,*step)
                    steps.append(step)
                    assert deficit(t)[0] <= 1
                    if not deficit(t)[0]:
                        break
            loss,e = deficit(t)
            value = None if not loss else distance(t,T)
            if loss:
                assert all(len(s)==n-2 for s in sets(t))
                assert value <= delta
                if value == delta:
                    assert h in T[e] and w not in T[e]
                    col2=[row[e] for row in t]
                    rw=next(i for i in range(2,n) if t[i][e]==w)
                    assert rank(col2[:rw]+col2[rw+1:])==n-1 and rank(col2+[h])==n
                    back=t
                    for rev in reversed(steps):
                        back=swap(back,*rev)
                        assert deficit(back)[0]<=1
                    assert back==rows
            out.append(dict(swaps=steps,loss=loss,distance=value))
    assert out
    return delta,out


def run():
    counts=Counter()
    witness=None
    n=4
    A=(1,2,4,8)
    for B in ((3,5,9,14),(3,6,12,8),(1,2,4,8)):
        assert rank(B)==n
        for minority in permutations(B):
            if any(x==y for x,y in zip(B,minority)):
                continue
            zeros={}
            starts=[]
            for maj1 in permutations(A):
                for maj2 in permutations(A):
                    if maj1 > maj2 or any(x==y for x,y in zip(maj1,maj2)):
                        continue
                    rows=(B,minority,maj1,maj2)
                    loss,d=deficit(rows)
                    if loss==0:
                        zeros.setdefault(sets(rows),rows)
                    elif loss==1:
                        starts.append(rows)
            for rows in starts:
                for target in zeros.values():
                    before,paths=openings(rows,target)
                    counts["state_target_pairs"]+=1
                    counts["openings"]+=len(paths)
                    for t in paths:
                        outcome=("zero" if not t["loss"] else
                                 "plateau" if before==t["distance"] else "strict")
                        counts[outcome]+=1
                    if all(t["loss"] and t["distance"]==before for t in paths):
                        counts["plateau_only_pairs"]+=1
                        if witness is None:
                            witness=dict(rows=rows,target=target,before=before,openings=paths)
    assert witness and all(counts[k] for k in ("zero","strict","plateau"))
    return dict(counts=counts,plateau_witness=witness)


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
