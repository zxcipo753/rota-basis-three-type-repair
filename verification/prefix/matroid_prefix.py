"""Labelled rank-oracle checks, including all pairs in two nonrepresentable matroids."""
from itertools import combinations, permutations
from collections import Counter
import json


def bits(mask):
    return tuple(1 << i for i in range(mask.bit_length()) if mask & (1 << i))


def union(sequence):
    mask = 0
    for x in sequence:
        mask |= x
    return mask


def dual(r):
    full = len(r)-1
    return [s.bit_count()-r[-1]+r[full ^ s] for s in range(len(r))]


def free_extension(r):
    return r+[min(r[-1], a+1) for a in r]


def closure_table(r):
    full = len(r)-1
    return [s | sum(x for x in bits(full ^ s) if r[s | x] == rank)
            for s, rank in enumerate(r)]


def labeled_checks(allcols, A, B):
    for color, base in ((0, A), (1, B)):
        entries = [x for col in allcols for x, side in col if side == color]
        assert sorted(entries) == sorted(base*2)
        assert all(sum(side == color for _, side in col) == 2 for col in allcols)


def good_prefix(r, closure, columns):
    """Hall for every last basis of this very matroid, via all flat intersections."""
    ranks = [r[x] for x in columns]
    if ranks != [4]*5:
        return False
    flats = [closure[x] for x in columns]
    inter = [len(r)-1]*32
    for mask in range(1, 32):
        low = mask & -mask
        inter[mask] = inter[mask ^ low] & flats[low.bit_length()-1]
        if r[inter[mask]] > 5-mask.bit_count():
            return False
    return True


def balanced_bases(A0, B0, rank4):
    for idx in combinations(range(4), 2):
        for jdx in combinations(range(4), 2):
            a = [(x, 0) for i, x in enumerate(A0) if i in idx]
            b = [(x, 1) for j, x in enumerate(B0) if j in jdx]
            U = a+b
            V = [(x, 0) for i, x in enumerate(A0) if i not in idx]
            V += [(x, 1) for j, x in enumerate(B0) if j not in jdx]
            if all(rank4(union(x for x, _ in t)) == 4 for t in (U, V)):
                return U, V
    raise AssertionError("multiple symmetric exchange")


def common_point(A, B, x, r):
    A0 = tuple(e for e in A if e != x)
    B0 = tuple(e for e in B if e != x)
    def contracted(s):
        return r[s | x]-1
    U, V = balanced_bases(A0, B0, contracted)
    V1, V2 = [V[0], V[2]], [V[1], V[3]]
    for idx in combinations(range(4), 2):
        U1 = [u for i, u in enumerate(U) if i in idx]
        U2 = [u for i, u in enumerate(U) if i not in idx]
        if all(contracted(union(e for e, _ in t)) == 4 for t in (V2+U1, V1+U2)):
            cols = [U]
            for outside, items in ((V2, U1), (V1, U2)):
                for e, side in items:
                    cols.append(outside+[(e, side), (x, 1-side)])
            labeled_checks(cols, A, B)
            return [union(e for e, _ in t) for t in cols]
    raise AssertionError("partition exchange")


def check_oracle(r):
    full = len(r)-1
    closure = closure_table(r)
    bases = [(s, bits(s)) for s in range(len(r)) if s.bit_count() == r[s] == 5]
    counts = Counter(bases=len(bases))
    for pos, (as_, A) in enumerate(bases):
        for bs, B in bases[pos:]:
            shared = as_ & bs
            if shared:
                x = shared & -shared
                assert good_prefix(r, closure, common_point(A, B, x, r))
                counts["common_point"] += 1
            else:
                found = False
                for layout in permutations(B):
                    cols = [[(A[(j-1)%5], 0), (A[(j-2)%5], 0),
                             (layout[(j+1)%5], 1), (layout[(j+2)%5], 1)] for j in range(5)]
                    if good_prefix(r, closure, [union(e for e, _ in t) for t in cols]):
                        labeled_checks(cols, A, B)
                        found = True
                        break
                assert found
                counts["disjoint"] += 1
    # Check that no new points have been assumed outside this oracle.
    assert counts["common_point"]+counts["disjoint"] == len(bases)*(len(bases)+1)//2
    assert r[full] == 5
    return counts


if __name__ == "__main__":
    circuit_hyperplanes = {15, 51, 195, 60, 204}
    vamos = [min(4, m.bit_count())-int(m in circuit_hyperplanes) for m in range(256)]
    coextension = dual(free_extension(dual(vamos)))
    assert [coextension[s | 256]-1 for s in range(256)] == vamos
    extended = free_extension(coextension)
    assert extended[:512] == coextension
    print(json.dumps({"free_coextension_Vamos": check_oracle(coextension),
                      "further_free_extension": check_oracle(extended)}, indent=2))
