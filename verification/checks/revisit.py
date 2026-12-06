"""A graphic obstruction to distinct bad columns, and its direct-sum lift."""
import json
from collections import Counter
from itertools import combinations
from dynamic import binary_rank, defect, marked_repair, swapped
from positive_checks import match_rows

CORE=((1,2,4,8),(4,8,2,1),(1,6,12,3),(6,3,1,12))


def branches(rows,bad,marked):
    children=[]
    for r,row in enumerate(rows):
        for j in range(len(rows)):
            if j==bad:continue
            other=swapped(rows,r,bad,j)
            d,new=defect(other)
            if d==0:raise AssertionError("A final exchange may use every donor")
            if d==1 and new==j and j not in marked:
                children.append(((r,bad,j),branches(other,j,marked|{j})))
    return children


def lift(n):
    assert n%4==0 and n>=16
    rows=[[0]*n for _ in range(n)]
    for r in range(n):
        block=(r//4)*4
        vals=CORE[r] if r<4 else tuple(1<<((j+r)%4) for j in range(4))
        rows[r][block:block+4]=vals
        for j,x in enumerate((3,6,7) if r in (2,3) else (1,2,4)):
            rows[r][(r+4*(j+1))%n]=x<<4
    blanks=[{r for r in range(n) if not rows[r][c]} for c in range(n)]
    for k,matching in enumerate(match_rows(blanks,range(n),n-7)):
        for c,r in enumerate(matching):rows[r][c]=1<<(7+k)
    return tuple(map(tuple,rows))


def check():
    assert defect(CORE)==(1,0) and all(binary_rank(r)==4 for r in CORE)
    assert marked_repair(CORE) is None and marked_repair(CORE,True) is None
    tree=branches(CORE,0,{0})
    repair=[(0,0,1),(3,0,3)]
    revisit=[(0,0,3),(0,3,2),(3,2,0),(3,0,1)]
    def sequence(a,moves):
        seq=[defect(a)]
        for move in moves:
            a=swapped(a,*move)
            seq.append(defect(a))
        return seq
    assert sequence(CORE,repair)==[(1,0),(1,0),(0,None)]
    assert sequence(CORE,revisit)==[(1,0),(1,3),(1,2),(1,0),(0,None)]
    tests={}
    for n in (16,20,24):
        a=lift(n)
        assert all(binary_rank(row)==n for row in a)
        assert sorted(Counter(frozenset(row) for row in a).values())==[2,n-2]
        assert sequence(a,repair)==[(1,0),(1,0),(0,None)]
        assert branches(a,0,{0})==tree
        tests[n]="same complete fresh-transfer tree"
    return dict(core=CORE,branches=tree,shortest_repair=repair,revisiting_transfers=revisit,lifts=tests)


if __name__=="__main__":
    print(json.dumps(check(),indent=2))

