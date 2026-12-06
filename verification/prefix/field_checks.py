"""Exact tests of the Fourier obstruction and the tight-hyperplane lift."""
from itertools import combinations
from math import gcd
from random import Random
import json
from algebra import axes, cyclic, det, normal, rank_mod


def fourier(n, p):
    w = next(x for x in range(2,p) if pow(x,n,p) == 1 and all(pow(x,i,p) != 1 for i in range(1,n)))
    B = [tuple(pow(w,i*j,p) for i in range(n)) for j in range(n)]
    assert det(B) % p
    return w,B


def affine(n, p):
    omega, B = fourier(n,p)
    m = n//2
    checks = 0
    for step in range(1,n):
        if gcd(n,step) > 1:
            continue
        w = pow(omega,step,p)
        weight = [pow(w,k*(k+1)//2,p) for k in range(n)]
        forms = []
        for j in range(n):
            poly = [1]
            roots = [pow(w,j+k,p) for k in range(1,m+1)]
            for z in roots:
                poly = [((poly[i-1] if i else 0) - z*(poly[i] if i<len(poly) else 0))%p
                        for i in range(len(poly)+1)]
            norm = [0]*n
            for k,v in enumerate(poly):
                norm[(j+k)%n] = v
            assert all(sum(x*y for x,y in zip(norm,B[step*(j+k)%n]))%p == 0 for k in range(1,m+1))
            assert all(norm[(j-k)%n] == 0 for k in range(1,m+1))
            assert sum(x*y for x,y in zip(norm,weight))%p == 0
            assert norm.count(0) < n
            forms.append(norm)
        assert rank_mod(forms,p) < n
        if n <= 11:
            actual = [normal(c) for c in cyclic(axes(n),[B[(step*i)%n] for i in range(n)])]
            assert all(rank_mod([a,f],p) == 1 for a,f in zip(actual,forms))
            assert not det(actual)%p
        checks += 1
    return checks


def nonlinear():
    rng = Random(7)
    results = []
    for p in (29,43):
        w,B = fourier(7,p)
        perm = list(range(7))
        for attempt in range(1,1001):
            rng.shuffle(perm)
            cols = cyclic(axes(7), [B[i] for i in perm])
            normals = [normal(c) for c in cols]
            value = det(normals)%p
            if value:
                assert all(rank_mod(c,p) == 6 for c in cols)
                assert rank_mod(normals,p) == 7
                assert len({(perm[(i+1)%7]-perm[i])%7 for i in range(7)}) > 1
                results.append(dict(p=p, root=w, permutation=perm.copy(), determinant_mod_p=value, attempt=attempt))
                break
        else:
            raise AssertionError("no non-affine completion")
    return results


def good_reduction():
    n = 7
    A = axes(n)
    B = [tuple(min(i+1,j+1) for i in range(n)) for j in range(n)]
    assert det(B) == 1
    points = [A[0][:2], A[1][:2], B[0][:2], B[1][:2]]
    assert all(det([points[i],points[j]]) for i,j in combinations(range(4),2))
    rng = Random(57)
    ids = list(range(n))
    order = list(range(n))
    for attempt in range(1,20001):
        rng.shuffle(ids)
        rng.shuffle(order)
        cols = cyclic([A[i] for i in order], [B[i] for i in ids])
        value = det([normal(c) for c in cols])
        if value % 2:
            return dict(A_order=order, B_order=ids, integer_normal_determinant=value, attempt=attempt)
    raise AssertionError("integral lift")


def hyperplane():
    rng = Random(4172)
    cases = 0
    for p in (3,7,11):
        for _ in range(60):
            A = axes(5)
            while True:
                B0 = [tuple(rng.randrange(p) for _ in range(4))+(0,) for _ in range(4)]
                if rank_mod(B0,p) == 4:
                    break
            b = tuple(rng.randrange(p) for _ in range(4))+(1,)
            used = (0,1)
            for take in combinations(range(4),2):
                U = [(A[i],0) for i in used]+[(B0[i],1) for i in take]
                V = [(A[i],0) for i in range(4) if i not in used]
                V += [(B0[i],1) for i in range(4) if i not in take]
                if all(rank_mod([x for x,_ in t],p) == 4 for t in (U,V)):
                    break
            else:
                raise AssertionError("mixed bases")
            V1,V2 = [V[0],V[2]],[V[1],V[3]]
            for take in combinations(range(4),2):
                U1,U2 = [U[i] for i in take],[U[i] for i in range(4) if i not in take]
                if all(rank_mod([x for x,_ in t],p) == 4 for t in (V2+U1,V1+U2)):
                    break
            else:
                raise AssertionError("local bases")
            cols = [[x for x,_ in U]]
            for L,D in ((V1,U2),(V2,U1)):
                for x,color in D:
                    cols.append([y for y,_ in L]+[x, A[4] if color else b])
            assert all(rank_mod(c,p) == 4 for c in cols)
            assert rank_mod([normal(c) for c in cols],p) == 5
            cases += 1
    return cases


if __name__ == "__main__":
    print(json.dumps(dict(affine_steps={f"{n}/{p}":affine(n,p) for n,p in
                        ((3,7),(7,29),(7,43),(11,23),(15,31),(19,191))},
                        nonaffine=nonlinear(), hyperplane_lifts=hyperplane(), integral_lift=good_reduction()),indent=2))
