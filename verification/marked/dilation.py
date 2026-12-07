"""Small direct checks of the block-specialized Frobenius coefficient formula."""
import json
from coefficients import inputs,terms


def evaluate(blocks,U,b,p):
    # Literal multiplication and truncation, in an order distinct from the
    # numerical certificate checker. Exponents use four bits apiece.
    n=len(U);unit=sum(1<<(4*j) for j in range(n));guard=8*unit;goal=b*unit
    poly={0:1}
    seen=[0]*n
    for rows,f in zip(reversed(blocks),reversed(terms(blocks,U,b,False))):
        for j in rows:seen[j]+=1
        lower=sum(max(0,b-(len(rows)-k))<<(4*j) for j,k in enumerate(seen))
        out={}
        for u,cu in poly.items():
            for v,cv in f:
                w=u+v
                if (guard+goal-w)&(guard+w-lower)&guard==guard:
                    out[w]=(out.get(w,0)+cu*cv)%p
        poly={w:c for w,c in out.items() if c}
    return poly.get(goal,0)


def check():
    results=[]
    for p,types,seed in [(2,(2,2,2),34),(3,(2,1,1),0)]:
        a,b,c=types;d=b+c;n=a+d;k=p
        blocks,U=inputs(a,b,c,seed,0,0,0)
        if p==3:U=[[1,1] for i in range(n)]
        base=evaluate(blocks,U,b,p);assert base
        expanded=[[h*n+j for h in range(k) for j in J] for J in blocks for _ in range(k)]
        matrix=[]
        for h in range(k):
            for row in U:
                left=[0]*(k*b);right=[0]*(k*c)
                left[h*b:(h+1)*b]=row[:b];right[h*c:(h+1)*c]=row[b:]
                matrix.append(left+right)
        actual=evaluate(expanded,matrix,k*b,p)
        # The repetition reorders the blocks by identical fixed permutations.
        sign=(-1)**(b*c*(k*(k-1)//2)*n*k)
        assert actual==sign*pow(base,k*k,p)%p
        results.append([p,n,k*n,base,actual])
    return {'prime_rank_dilated_rank_base_and_lift':results}

if __name__=='__main__':
    print(json.dumps(check()))
