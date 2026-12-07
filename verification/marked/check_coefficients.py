"""Reproduce the numerical certificates and compare them with the typeset table."""
from collections import defaultdict
from pathlib import Path
from math import gcd
import argparse
import json
import subprocess
from coefficients import compute


def check(executable):
    base=Path(__file__).resolve().parent
    rows=json.loads((base/'coefficients.json').read_text())
    data=[];peak=0
    table=defaultdict(list)
    for a,b,c,seed,mode,s,field,value in rows:
        if executable:
            modulus=field or 1000000007
            result=subprocess.run([str(executable),*map(str,(a,b,c,seed,1,mode,s,modulus))],check=True,capture_output=True,text=True)
            parts=result.stdout.strip().split()
            assert len(parts)==9,(a,b,c,seed,result.stdout)
            actual,live=map(int,parts[-2:])
            assert actual==(value if field else value%modulus)
        else:
            actual,live=compute((a,b,c,seed,mode,s,field))
            assert actual==value,(a,b,c,seed,value,actual)
        peak=max(peak,live)
        table[(a,b,c)].append((seed,s,field,value))
        data.append(actual)
    tex=(base.parents[1]/'paper/main.tex').read_text('ascii')
    for key,entries in table.items():
        ins=[f'$({k},{s})$' for k,s,f,v in entries if not f]
        vs=[v for k,s,f,v in entries if not f]
        ext=[f'$({k},{s};{v})$' for k,s,f,v in entries if f]
        texts=(ins+['',''])[:2]+([f'${gcd(*vs)}$'] if vs else [''])+(ext+[''])[:1]
        line='$('+','.join(map(str,key))+')$ & '+' & '.join(texts)
        assert line in tex,(key,line)
    return dict(evaluations=len(rows),types=len(table),peak_frontier=peak)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--binary',type=Path)
    options=ap.parse_args()
    print(json.dumps(check(options.binary)))
