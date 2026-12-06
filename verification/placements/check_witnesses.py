"""Check the prescribed row degrees, the two coefficient expansions and the printed values."""
from collections import defaultdict
from pathlib import Path
import argparse
import json
import matching_coefficients
import minor_coefficients

BASE = Path(__file__).resolve().parent


def check(method, paper):
    rows = json.loads((BASE/'witnesses.json').read_text())
    tables = defaultdict(list)
    binary_nonzero = 0
    for r in rows:
        a,b,c = r['typ']
        n = a+b+c
        assert len(r['rows'])==n and len(r['columns'])==b+c
        assert all(0 <= m < 1 << n for m in r['rows']+r['columns'])
        assert all(s.bit_count()==b+c for s in r['rows'])
        assert all(sum((s>>j)&1 for s in r['rows'])==b+c for j in range(n))
        if method=='matchings':
            value = matching_coefficients.coefficient(r)
        else:
            value = minor_coefficients.coefficient(r)
            residue = minor_coefficients.coefficient(r, modulus=2)
            assert residue == value % 2
        assert value == r['value'], (r['typ'], value)
        tables[a,b,c].append(value)
        binary_nonzero += value % 2
    tex = paper.read_text('ascii')
    for typ,values in tables.items():
        row = '$('+','.join(map(str,typ))+')$ & $'+', '.join(map(str,values))+'$'
        assert row in tex, typ
    assert len(rows)==25 and len(tables)==13
    return dict(integers=len(rows),types=len(tables),odd_evaluations=binary_nonzero,
                binary_replays=len(rows) if method=='minors' else 0)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('method',choices=['matchings','minors'])
    parser.add_argument('paper',type=Path)
    args=parser.parse_args()
    print(json.dumps(check(args.method,args.paper)))
