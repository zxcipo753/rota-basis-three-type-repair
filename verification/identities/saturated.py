"""Build saturated binary arrays without starting from zeros and replay shortest repairs."""
from collections import Counter
from itertools import combinations
from random import Random
import json


def rank(vectors):
    pivots = {}
    for v in vectors:
        while v:
            bit = v.bit_length()
            if bit not in pivots:
                pivots[bit] = v
                break
            v ^= pivots[bit]
    return len(pivots)


def saturated(b):
    return all(any(x & ((1 << i) | (1 << j)) == 0 for x in b)
               for i,j in combinations(range(len(b)),2))


def frames(n, rng):
    tree = [(1 << i) | (1 << (i+1)) for i in range(n-1)] + [1 | (1 << (n//2)) | (1 << (n-1))]
    for _ in range(50000):
        values = [v | (rng.randrange(1 << (n-3)) << 3) for v in (3,5,6,7)]
        values += [rng.randrange(1,1 << n) for _ in range(n-4)]
        if rank(values)==n and saturated(values):
            assert set([1,2,4] + [x & 7 for x in values]) >= set(range(1,8))
            break
    else:
        raise AssertionError("Fano minor not obtained")
    assert rank(tree)==n and saturated(tree)
    return {"double-star":tree, "Fano-minor":values}


def generate(n, b, rng):
    # Start from arbitrary columnwise distinct majority rows. The two missing
    # axes in each column can be read off before choosing the minority rows.
    rows=[]
    for _ in range(n-2):
        for trial in range(1000):
            p=rng.sample(range(n),n)
            if all(all(p[j]!=row[j] for row in rows) for j in range(n)):
                rows.append(p)
                break
        else:
            return None
    axes=tuple(tuple(1 << x for x in r) for r in rows)
    masks=[((1 << n)-1)^sum(r[j] for r in axes) for j in range(n)]
    bad=rng.randrange(n)
    valid=[]
    for j,mask in enumerate(masks):
        pairs=[(x,y) for x in b for y in b if rank((x&mask,y&mask))==2-(j==bad)]
        rng.shuffle(pairs)
        valid.append(pairs)
    order=sorted(range(n),key=lambda j:len(valid[j]))
    vals=[[0]*n for _ in (0,1)]
    def place(i,u,v):
        if i==n: return True
        j=order[i]
        for x,y in valid[j]:
            if x in u or y in v:continue
            vals[0][j],vals[1][j]=x,y
            if place(i+1,u|{x},v|{y}):return True
        return False
    if place(0,set(),set()):
        return tuple(tuple(a) for a in vals)+axes
    return None


def deficits(rows):
    return [len(rows)-rank(col) for col in zip(*rows)]


def swap(rows, move):
    r,a,b=move
    row=list(rows[r])
    row[a],row[b]=row[b],row[a]
    return rows[:r]+(tuple(row),)+rows[r+1:]


def repair(rows):
    n=len(rows)
    moves=[(r,a,b) for r in range(n) for a,b in combinations(range(n),2)]
    # A zero reached in one swap must touch the unique bad column.
    def walk(state, left, previous):
        delta=deficits(state)
        if not any(delta):return []
        bad=delta.index(1)
        for move in moves:
            if move==previous or (left==1 and bad not in move[1:]):continue
            alt=swap(state,move)
            _,a,b=move
            loss=delta[bad]-(bad in (a,b))+2*n-rank(r[a] for r in alt)-rank(r[b] for r in alt)
            if loss==0:return [move]
            if loss==1 and left>1:
                tail=walk(alt,left-1,move)
                if tail is not None:return [move]+tail
        return None
    for length in (1,2,3):
        path=walk(rows,length,None)
        if path is not None:
            cur=rows
            assert sum(deficits(cur))==1
            for step in path:
                cur=swap(cur,step)
                assert sum(deficits(cur))<=1
            assert not any(deficits(cur))
            return path
    return None


def run():
    rng=Random(26651206); result={}
    for n in (5,6,7):
        for name,b in frames(n,rng).items():
            counts=Counter();seen=set(); witness=None
            for trial in range(2500):
                if len(seen)==40:break
                rows=generate(n,b,rng)
                if rows is None or rows in seen:continue
                assert sum(deficits(rows))==1 and all(sorted(r)==sorted(b) for r in rows[:2])
                seen.add(rows)
                found=repair(rows)
                counts[len(found) if found is not None else "unresolved"]+=1
                if found is not None and len(found)==3 and witness is None:
                    first_states=[swap(rows,(r,j,k)) for r in range(n) for j,k in combinations(range(n),2)]
                    losses=Counter(sum(deficits(v)) for v in first_states)
                    legal=[v for v in first_states if sum(deficits(v))==1]
                    candidates=0
                    for v in legal:
                        bad=deficits(v).index(1)
                        for r in range(n):
                            for j in range(n):
                                if j!=bad:
                                    assert sum(deficits(swap(v,(r,j,bad))))>0
                                    candidates+=1
                    assert not losses[0]
                    witness={"rows":rows,"repair":found,"legal_first_moves":len(legal),"terminal_checks":candidates}
            assert len(seen)==40
            result[f"{n} {name}"]={"minority":b,"distances":dict(counts)}
            if witness:result[f"{n} {name}"]["distance_three_witness"]=witness
    return result


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
