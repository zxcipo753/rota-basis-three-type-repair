"""Reconstruct the 3,961-column binary system from the twelve printed orbit types."""
from itertools import combinations
from pathlib import Path
import json

FULL = (1<<7)-1


def word_space():
    triples = [m for m in range(FULL) if m.bit_count()==3]
    fixed = []
    def choose(start,selected,left):
        if len(selected)==6:
            if not any(left):
                fixed.append(tuple(selected)+(7,))
            return
        for i in range(start,len(triples)):
            m=triples[i]
            residual=[v-(m>>j&1) for j,v in enumerate(left)]
            if min(residual)>=0 and max(residual)<=5-len(selected):
                choose(i+1,selected+[m],residual)
    choose(0,[],[2,2,2,3,3,3,3])
    words=set()
    for t in combinations(range(7),3):
        p=t+tuple(j for j in range(7) if j not in t)
        tab=[sum(1<<p[j] for j in range(7) if mask>>j&1) for mask in range(128)]
        for x in fixed:
            words.add(tuple(sorted(tab[v] for v in x[:6]))+(tab[7],))
    return words


def map_table(p):
    return [sum(1<<p[j] for j in range(7) if m>>j&1) for m in range(128)]


def act(x,t):
    return tuple(sorted(t[v] for v in x[:6]))+(t[x[6]],)


def find_orbits(words,generators):
    generators=list(map(map_table,generators))
    index, reps={},[]
    for x in sorted(words):
        if x in index:
            continue
        i=len(reps)
        reps.append(x)
        index[x]=i
        queue=[x]
        while queue:
            old=queue.pop()
            for t in generators:
                v=act(old,t)
                if v not in index:
                    index[v]=i
                    queue.append(v)
    assert len(index)==len(words)
    return reps,index


def column(x, index):
    # Distinct axis labels make a matching. Store its outputs unsorted
    # until the seventh slot, to use precisely the exterior quotient.
    out=0
    slots=sorted(range(7),key=lambda i:x[i])
    vals=[0]*7
    def rec(s,avail):
        nonlocal out
        if s==7:
            if len(set(vals[:6]))==6:
                y=tuple(sorted(vals[:6]))+(vals[6],)
                out ^= 1<<index[y]
            return
        j=slots[s]
        options=avail & ~x[j]
        while options:
            bit=options & -options
            options-=bit
            vals[j]=FULL ^ x[j] ^ bit
            rec(s+1,avail-bit)
    rec(0,FULL)
    return out


def reduce(column,pivots):
    while column:
        a=column.bit_length()-1
        if a not in pivots:
            break
        column ^= pivots[a]
    return column


def check():
    data=json.loads(Path(__file__).with_name('prefix.json').read_text())
    words=word_space()
    shift=tuple((i+1)%7 for i in range(7))
    scale=tuple((2*i)%7 for i in range(7))
    swap=(1,0,2,3,4,5,6)
    full,big_idx=find_orbits(words,[shift,swap])
    types={big_idx[tuple(x)] for x in data['targets']}
    reps,idx=find_orbits(words,[shift,scale])
    wanted=sum(1<<i for i,y in enumerate(reps) if big_idx[y] in types)
    pivots={}
    for x in reps:
        v=reduce(column(x,idx),pivots)
        if v:
            pivots[v.bit_length()-1]=v
    assert len(words)==82845 and len(full)==32 and len(reps)==3961
    assert len(types)==12 and wanted and len(pivots)==1766
    assert reduce(wanted,pivots)==0
    return dict(words=len(words),full_orbits=len(full),affine_orbits=len(reps),
                rank=len(pivots),augmented_rank=len(pivots))

if __name__=='__main__':
    print(json.dumps(check()))
