"""Rank semigroups, induction on the middle multiplicity, and Frobenius residue classes."""
from collections import defaultdict
from heapq import heappop, heappush
from math import gcd
from pathlib import Path
import json
import sys


def conductor(gens):
    """Shortest representatives of all residues, checked by a direct sum recurrence."""
    m = min(gens)
    distances = [float('inf')] * m
    distances[0] = 0
    queue = [(0,0)]
    while queue:
        x,r = heappop(queue)
        if x!=distances[r]:
            continue
        for g in gens:
            s = (r+g)%m
            if x+g < distances[s]:
                distances[s] = x+g
                heappush(queue,(x+g,s))
    assert all(isinstance(x,int) for x in distances)
    first = max(distances)-m+1
    attainable = {0}
    for x in range(1,first+m):
        if any(x-g in attainable for g in gens):
            attainable.add(x)
    assert first-1 not in attainable and all(x in attainable for x in range(first,first+m))
    return first


def check(previous):
    base = Path(__file__).resolve().parent
    values = defaultdict(list)
    for r in json.loads((base/'witnesses.json').read_text()):
        values[tuple(r['typ'])].append(r['value'])
    old = defaultdict(list)
    for a,b,c,seed,mode,s,field,v in json.loads(previous.read_text()):
        assert v
        old[tuple(sorted((a,b,c)))].append((field,v))

    def old_all(t):
        entries = old[tuple(sorted(t))]
        d = gcd(*(abs(v) for f,v in entries if not f))
        return d==1 or (d>0 and d&(d-1)==0 and any(f==16 and v for f,v in entries))
    def all_field(t):
        return gcd(*values[t])==1 or old_all(t)

    # For b >= 3c-1 the analytic inequality b >= c+ceil((b+c-1)/2)
    # permits induction for every r>4. Enumerate its finite complement.
    residual = {(b,c,r) for c in range(1,5) for b in range(5,3*c-1)
                for r in range(5,(b+c)//2+1) if b<r+c}
    assert residual=={(7,3,5),(6,4,5),(7,4,5),(8,4,5),(8,4,6),(9,4,6),(10,4,7)}
    assert all(all_field(t) for t in residual)
    holes = {7:[(20,4,5),(21,5,5)], 8:[(21,4,5),(22,5,5),(23,5,6)],
             9:[(24,5,6),(25,6,6)], 10:[(27,6,7)]}
    for b,rows in holes.items():
        for a,r,t in rows:
            assert a == b+4+r+t
            assert all(j<=4 or b==j+4 or all_field((b,4,j)) for j in (r,t))
    assert all(all_field(t) for t in [(5,5,5),(6,5,5),(6,4,6)])
    for s in range(5,10):
        assert all(old_all((s,r,s)) for r in (2,3))
    assert old_all((5,4,5))
    for r in range(2,8):
        assert old_all((r,4,4))
    assert any(f==16 and v for f,v in old[(1,4,4)])
    assert gcd(*(v for f,v in old[(3,4,5)] if not f))==1

    result = {}
    result['5'] = [conductor([10,12,13,14,15,16])]
    result['6'] = [conductor([12,14,15,16,18,20,22]),conductor(range(12,17))]
    assert gcd(*values[8,4,8])==32
    result['8'] = [conductor(range(16,21))]
    for s,x,divisor in [(7,5,625),(9,6,3125)]:
        d = 2*s
        assert gcd(*values[s,4,s])==divisor and gcd(divisor,*values[s,x,s])==1
        result[str(s)] = [conductor([d,d+2,d+3,d+4]),
                          conductor([d,d+1,d+2,d+3,d+4]),
                          conductor([d,d+1,d+2,d+3,d+x])]
    assert result == {'5':[22],'6':[26,36],'7':[58,56,42],'8':[64],'9':[92,90,72]}
    thresholds = [max(result[str(s)])-2*s for s in range(5,10)]
    assert thresholds == [12,24,44,48,74]
    return dict(dominance_residual_types=len(residual),covered_pairs=sum(map(len,holes.values())),
                conductors=result,first_multiplicities=thresholds)


if __name__=='__main__':
    print(json.dumps(check(Path(sys.argv[1]))))
