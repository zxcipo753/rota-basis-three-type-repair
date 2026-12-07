"""Raw rank-six grouped coefficient and actual completions with two or three different bases."""

from itertools import combinations, permutations
from random import Random
from arithmetic import Ring, basis, identity, sign
from grouped_forms import axes, comp, form, parts
from matroid_bundles import partition
from weighted import linear, row_factor


def small(R, X):
    n = 6
    c = 2
    ids = tuple(range(n))
    axis = tuple(tuple(range(2 * i, 2 * i + 2)) for i in range(3))
    p = [(v, sign(sum(v, ()))) for v in parts(ids, c)]
    tables = [
        {
            (Q, Z): form(R, X, A, Q, Z)
            for Q in combinations(ids, c)
            for Z in combinations(ids, c)
        }
        for A in axis
    ]
    total = 0
    for labels, sl in p:
        for missing, sm in p:
            term = 1
            for i in range(3):
                term = R.mul(term, tables[i][labels[i], missing[i]])
                if not term:
                    break
            total = R.add(total, R.sign(term, sl * sm))
    return total


def sample(R, c, rng):
    r = 2
    m = r * c
    n, hu, Z, pairs = axes(r, c)
    A = identity(n)
    known = []
    axes_labels = []
    B_labels = []
    for K, F, U, V in pairs:
        for T, L in ((U, F[:c]), (V, F[c:])):
            Q = comp(n, T + L)
            axes_labels.append(T)
            B_labels.append(Q)
    axes_labels.append(hu)
    B_labels.append(sum((K for K, F, U, V in pairs), ()))
    # An elementary shear of I. Accept it exactly when the missing coordinate
    # functionals stack to a basis; this checks a noncoordinate example.
    for tr in range(100):
        B = list(A)
        j, k = rng.sample(range(n), 2)
        B[j] = tuple(R.add(x, y) for x, y in zip(A[j], A[k]))
        B = tuple(B)
        prefix = [list(T) + [n + j for j in Q] for T, Q in zip(axes_labels, B_labels)]
        # Under this elementary shear, B vectors have support of size at most two.
        # Solve each annihilator by elementary row operations.
        normals = []
        for pre in prefix:
            rows = [list((A + B)[j]) for j in pre]
            piv = []
            pos = 0
            for j in range(n):
                pivot = next((l for l in range(pos, len(rows)) if rows[l][j]), None)
                if pivot is None:
                    continue
                rows[pos], rows[pivot] = rows[pivot], rows[pos]
                inv = R.inv(rows[pos][j])
                rows[pos] = [R.mul(x, inv) for x in rows[pos]]
                for l in range(len(rows)):
                    if l != pos and rows[l][j]:
                        f = R.neg(rows[l][j])
                        rows[l] = [
                            R.add(x, R.mul(f, y)) for x, y in zip(rows[l], rows[pos])
                        ]
                piv.append(j)
                pos += 1
            if len(piv) != n - c:
                break
            for free in comp(n, tuple(piv)):
                vec = [0] * n
                vec[free] = 1
                for i, q in enumerate(piv):
                    vec[q] = R.neg(rows[i][free])
                normals.append(tuple(vec))
        if len(normals) == n and R.det(normals):
            break
    else:
        raise AssertionError
    C = [basis(R, n, rng) for _ in range(c)]
    assert len(set(C)) == c
    frames = A + B + sum(C, ())
    ind = linear(R, frames)
    split = [
        partition([(j, 0) for j in range((h + 2) * n, (h + 3) * n)], prefix, ind)
        for h in range(c)
    ]
    physical = []
    for i, fixed in enumerate(prefix):
        local = [q[i] for q in split]

        def fill(h, cols):
            if h == c:
                return cols
            for order in permutations(local[h]):
                after = [col + [x] for col, x in zip(cols, order)]
                if all(ind(tuple(col)) for col in after):
                    answer = fill(h + 1, after)
                    if answer:
                        return answer
            return None

        localcols = fill(0, [fixed[:] for _ in range(c)])
        assert localcols
        physical += localcols
    assert all(len(col) == n and ind(tuple(col)) for col in physical)
    row_factor([[j for j in col if j < n] for col in physical], m)
    row_factor([[j for j in col if n <= j < 2 * n] for col in physical], m)
    for h in range(c):
        assert sorted(col[2 * m + h] for col in physical) == list(
            range((h + 2) * n, (h + 3) * n)
        )


if __name__ == "__main__":
    rng = Random(806)
    scalar = small(Ring(0), identity(6))
    assert scalar == -6
    for fld in (0, 2, 3, 4, 5, 16, 1000003):
        R = Ring(fld)
        X = basis(R, 6, rng)
        for Y in (X, (X[1],) + X[1:]):
            want = R.sign(
                R.mul(abs(scalar) % 2 if R.binary else abs(scalar), R.det(Y)), scalar
            )
            assert small(R, Y) == want
        for c in (2, 3):
            sample(R, c, rng)
        print(
            "independent final bases",
            fld,
            "r=1,c=2 scalar",
            scalar,
            "and two realized completions",
            flush=True,
        )
