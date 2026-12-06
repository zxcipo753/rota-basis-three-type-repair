"""Search for a binary counterexample to fresh-column defect transfers.

The search output is used only to select a witness. The verifier rechecks
every permissible branch of that witness without sampling.
"""
import itertools
import json
import random
import sys
from collections import Counter
from dynamic import binary_rank, defect, marked_repair, swapped


def search(n, limit, graphic, seed, no_flat=0, allow_final_return=0):
    rng = random.Random(seed)
    y = tuple(1 << i for i in range(n))
    if graphic:
        # The coordinate tree is a path. Every interval is another edge.
        vectors = [((1 << (j-i))-1)<<i for i in range(n) for j in range(i+1,n+1)]
    else:
        vectors = list(range(1,1<<n))
    starts = 0
    for _ in range(limit):
        while True:
            b = rng.sample(vectors,n)
            if binary_rank(b) == n and (not no_flat or all(sum(not (x & ~m) for x in b) != m.bit_count() for m in range(1,(1 << n)-1))):
                break
        rows = tuple(tuple(rng.sample(row,n)) for row in [b,b]+[y]*(n-2))
        # D=1 is rare at larger ranks. Move towards the level set, retaining
        # occasional uphill steps. The final certificate does not use these.
        D = defect(rows)[0]
        for move in range(40):
            if D == 1:
                starts+=1
                if marked_repair(rows,bool(allow_final_return)) is None:
                    return dict(n=n,graphic=graphic,seed=seed,examined=starts,rows=rows)
                break
            r=rng.randrange(n);i,j=rng.sample(range(n),2)
            other=swapped(rows,r,i,j); new=defect(other)[0]
            if new<=D or rng.random()<0.02:
                rows,D=other,new
    return dict(n=n,graphic=graphic,seed=seed,examined=starts,rows=None)


if __name__ == "__main__":
    print(json.dumps(search(*map(int,sys.argv[1:])),indent=2))

