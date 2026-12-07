"""Rank-nine cofactor permanent and the additional rank blocks for equal minorities."""
from collections import defaultdict
from itertools import permutations
from math import gcd, prod
from pathlib import Path
import json
import sys
from block_ranges import conductor
from matching_coefficients import coefficient as matching_coefficient
from minor_coefficients import coefficient as minor_coefficient


def permanent(record):
    """Cofactor expansion followed by Ryser inclusion-exclusion on the nine columns."""
    n = 9
    columns = record['columns'][:4]
    rows = []
    for indices in record['rows']:
        support = [j for j in range(n) if indices >> j & 1]
        w = [0]*n
        for pos,j in enumerate(support):
            other = [x for x in support if x!=j]
            det = 0
            for perm in permutations(range(4)):
                if all(columns[g] >> other[h] & 1 for h,g in enumerate(perm)):
                    inversions = sum(u>v for h,u in enumerate(perm) for v in perm[h+1:])
                    det += (-1)**inversions
            w[j] = (-1)**pos * det
        rows.append(w)
    return sum((-1)**(n-mask.bit_count()) * prod(
               sum(w[j] for j in range(n) if mask >> j & 1) for w in rows)
               for mask in range(1 << n))


def check(paper):
    base = Path(__file__).resolve().parent
    rows = json.loads((base/'additional_witnesses.json').read_text())
    old = json.loads((base/'witnesses.json').read_text())
    tex = paper.read_text('ascii')
    values = defaultdict(list)
    printed = defaultdict(list)
    for r in rows:
        a,b,c = r['typ']
        n = a+b+c
        assert len(r['rows'])==n and len(r['columns'])==b+c
        assert all(0<=m<1<<n for m in r['rows']+r['columns'])
        assert all(m.bit_count()==b+c for m in r['rows'])
        assert all(sum(m>>j&1 for m in r['rows'])==b+c for j in range(n))
        v = matching_coefficient(r)
        assert v==minor_coefficient(r)==r['value'] and minor_coefficient(r,2)==v%2
        if r['typ']==[4,4,1]:
            assert r['columns'][-1]==511 and permanent(r)==v==4
            for masks in [r['rows'],r['columns'][:4]]:
                assert ','.join(map(str,masks)) in tex
        else:
            values[tuple(sorted(r['typ']))].append(v)
            printed[a,b,c].append(v)
    for typ, entries in printed.items():
        literal = '$('+','.join(map(str,typ))+')$ & $'+', '.join(map(str,entries))+'$'
        assert literal in tex
    assert gcd(*values[6,6,8])==4
    rank19 = [r['value'] for r in old if r['typ']==[7,5,7]] + values[5,7,7]
    rank20 = values[6,7,7]
    assert gcd(*rank19,*rank20)==1 and any(v%2 for v in rank20)
    assert gcd(*values[6,9,9])==1
    blocks = [
        [[10,12,13,14,15,16]],
        [[12,14,15,16,18,20,22],[12,13,14,15,16,20]],
        [[14,16,17,18,20],[14,15,16,17,19],[14,15,16,17,20]],
        [[16,17,18,19,20]],
        [[18,20,21,22,24],[18,19,20,21,24]],
    ]
    cond = [[conductor(gens) for gens in cases] for cases in blocks]
    assert cond==[[22],[26,24],[44,42,42],[64],[74,72]]
    limits = [max(arr)-2*s for s,arr in enumerate(cond,5)]
    assert limits==[12,14,30,48,56]
    assert '&'.join(map(str,limits))+'.' in tex
    return dict(additional_integer_evaluations=len(rows), binary_replays=len(rows),
                rank_nine_permanent=4, conductors=cond, first_multiplicities=limits)


if __name__=='__main__':
    print(json.dumps(check(Path(sys.argv[1]))))
