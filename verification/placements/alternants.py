"""Normalized placement sums and the corresponding five-group slot coefficient."""
from collections import Counter
from itertools import permutations, product
from math import factorial, prod
import json
from matching_coefficients import coefficient as by_matchings
from minor_coefficients import coefficient as by_minors


AXES = {
    3: ('024', '135', '156', '234', '036', '045', '126'),
    4: ('0235', '0678', '0134', '1678', '0124', '2578', '1234', '3568', '4567'),
}


def orientation(seq):
    return (-1) ** sum(a > b for pos,a in enumerate(seq) for b in seq[pos+1:])


def signed_missing(axes):
    """Choose the permutation of normal-coordinate columns first."""
    m = len(axes[0])
    n = len(axes)
    ground = set(range(n))
    private = []
    for j in range(n-1):
        private.append({k: sorted(ground-set(axes[j])-{k}) for k in ground-set(axes[j])})
    # Tabulate the two private brackets and the group sign for each choice.
    pairs = []
    for j in range(0,n-1,2):
        local = {}
        for k, u in private[j].items():
            for l, v in private[j+1].items():
                if k == l or set(u).intersection(v):
                    continue
                last, = ground-set(u)-set(v)
                factor = orientation(u+v+[last])
                factor *= orientation(axes[j]+u+[k])*orientation(axes[j+1]+v+[l])
                local[k,l] = last, factor
        pairs.append(local)
    tally = Counter()
    for missing in permutations(range(n)):
        final = []
        weight = 1
        for s, options in enumerate(pairs):
            entry = options.get(missing[2*s:2*s+2])
            if entry is None:
                break
            label, factor = entry
            final.append(label)
            weight *= factor
        else:
            last = axes[-1]+final+[missing[-1]]
            if len(set(last)) == n:
                tally[missing[-1], weight * orientation(last) * orientation(missing)] += 1
    return tally


def slot_evaluation(axes):
    m = len(axes[0])
    n = len(axes)
    # One column of U per private group and one for the singleton group.
    # Only the private group and the singleton may occur in a private column.
    return dict(typ=[m,m,1],
                rows=[sum(1 << j for j in range(n) if i not in axes[j]) for i in range(n)],
                columns=[(3 << (2*s)) | (1 << (n-1)) for s in range(m)] + [(1 << n)-1])


def check():
    results = []
    for m, words in AXES.items():
        axes = [list(map(int, s)) for s in words]
        assert all(sum(i in row for row in axes)==m for i in range(2*m+1))
        tally = signed_missing(axes)
        signed = sum(sign*total for (k,sign), total in tally.items())
        record = slot_evaluation(axes)
        auxiliary = by_matchings(record)
        assert auxiliary == by_minors(record)
        assert abs(auxiliary) == abs(signed) == (4 if m==3 else 16)
        if m==3:
            assert tally == {(3,1):4, (4,1):2, (4,-1):2, (5,1):2, (5,-1):2}
        results.append(dict(rank=2*m+1, normalized=signed, auxiliary=auxiliary,
                            contributions=sum(tally.values())))
    # The multiplicity calculation in the rank-four kernel and normal
    # form in (Z/8)[z]/(z^3-2) also have short finite checks.
    multiplicities = [m for m in product(range(8), repeat=4) if sum(m)==7]
    assert all(prod(map(factorial, m)) % 4 == 0 for m in multiplicities)
    z = (1,0,0)
    powers = [z]
    for _ in range(9):
        z = (2*z[2]%8,z[0],z[1])
        powers.append(z)
    assert powers[3] == (2,0,0) and powers[8] == (0,0,4) and powers[9] == (0,0,0)
    return dict(placements=results, multiplicities=len(multiplicities), barrier_coefficients=powers[8])


if __name__=='__main__':
    print(json.dumps(check()))
