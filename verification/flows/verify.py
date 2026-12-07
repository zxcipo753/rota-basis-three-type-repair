"""Check integral designs, obstruction examples, physical arrays and signed coefficients."""

from itertools import combinations
from uv import allocation, candidates, envelope, find, hall_cut, support, switched_exact
from families import boundary, equilateral, even_four, overlap_support
from physical import check_weights, plan, run_plan, four, ordinary_mixed
from census import census, any_candidate
import integers


def tests():
    cnt = 0
    for a in range(1, 9):
        for b in range(1, 7):
            for c in range(1, 7):
                for lam, ms in candidates(a, b, c):
                    if len(ms) > 9:
                        continue
                    for mode in (0, 1):
                        g = support(a + b + c, b // lam, ms, mode)
                        w = allocation(a, b, c, lam, ms, g)
                        assert (hall_cut(a, b, c, lam, ms, g) is None) == (
                            w is not None
                        )
                        if w is not None:
                            check_weights((a, b, c), lam, ms, g, w)
                        cnt += 1
    assert cnt == 692
    print("Dinic versus every subset, fixed incidence matrices", cnt, flush=True)
    ms = (5, 5, 5, 6, 6)
    t = (9, 9, 9)
    g = support(27, 3, ms)
    print("9,9,9 cyclic violated cut", hall_cut(*t, 3, ms, g))
    assert allocation(*t, 3, ms, g) is None and envelope(*t, 3, ms)
    g = switched_exact(*t, 3, ms)
    assert g is not None and hall_cut(*t, 3, ms, g) is None
    for p in (3, 5, 7, 13):
        for q in range(3, 33):
            check_weights(*equilateral(p, q))
    for b in range(6, 22):
        for D in (0, 1):
            for k in range(1, b + 1, 2):
                check_weights(*boundary(b, b + D + k, 2 * b + D))
    for b in range(2, 6):
        for z in (2 * b, 2 * b + 1):
            for y in range(b, z + 1):
                if (b + y + z) % 2 and z < b + y:
                    check_weights(*plan((b, y, z)))
    for a, b, widths in [
        (5, 2, (3, 3, 3)),
        (9, 3, (5, 5, 5)),
        (11, 3, (4, 4, 4, 5)),
        (13, 3, (4, 5, 5, 5)),
    ]:
        c = b
        n = a + b + c
        groups = support(n, 1, widths)
        weights = allocation(a, b, c, b, widths, groups)
        check_weights((a, b, c), b, widths, groups, weights)
        assert hall_cut(a, b, c, b, widths, groups) is None
        demand = tuple((a + b) * m - b * n for m in widths)
        print(
            "dominance seed",
            (b, c, a),
            "rank",
            n,
            "widths",
            widths,
            "residual demand",
            demand,
            "all cuts pass",
        )
    for p in [3, 5, 7, 11, 23]:
        assert any_candidate((p, p, p)) is None
    for t in [(14, 14, 15), (22, 22, 23), (26, 26, 27)]:
        print("twice-prime test", t, find(t, tries=12), flush=True)
    assert any_candidate((22, 22, 23)) is None
    # Check the actual overlap construction at its sufficient bounds and below.
    for v, u, lam, y in [
        (3, 2, 1000, 3001),
        (3, 3, 1000, 4500),
        (4, 3, 1000, 4001),
        (7, 6, 35, 260),
    ]:
        b = v * lam
        a = y
        c = y + 1
        ms, g = overlap_support(a, b, c, v, u)
        w = allocation(a, b, c, lam, ms, g)
        assert w is not None
        check_weights((a, b, c), lam, ms, g, w)
    for b in range(16, 50, 2):
        for a, c in ((b + 4, b + 4), (2 * b - 11, b), (b + 7, b + 13)):
            if a - b >= 4 and b + c - a >= 11:
                check_weights(*even_four(a, b, c))
    for v, u, lam in [(4, 3, 2000), (7, 6, 2000)]:
        b = v * lam
        a = b
        c = b // 2 + 1
        ms, g = overlap_support(a, b, c, v, u)
        w = allocation(a, b, c, lam, ms, g)
        check_weights((a, b, c), lam, ms, g, w)
    print(
        "composite cores 120; boundary profiles and four overlap examples passed",
        flush=True,
    )


def weighted_obstruction():
    from physical import rank_vectors
    from arithmetic import Ring

    bad = {
        frozenset(t)
        for t in [(0, 1, 2, 3), (0, 1, 4, 5), (0, 1, 6, 7), (2, 3, 4, 5), (2, 3, 6, 7)]
    }

    def va(z):
        z = frozenset(z)
        return 3 if z in bad else min(4, len(z))

    def fano(z):
        return rank_vectors([tuple((x >> i) & 1 for i in range(3)) for x in z], Ring(2))

    for name, B, C1, C2, rk in [
        ("U2,4", (0, 1), (), (2,), lambda z: min(2, len(set(z)))),
        ("Fano", (1, 2, 4), (7,), (7,), fano),
        ("Vamos", (0, 2, 4, 6), (), (1, 3), va),
    ]:
        subs = [w for k in range(len(B) + 1) for w in combinations(B, k)]
        ranks = [[rk(A + w) - rk(A) for w in subs] for A in (C1, C2)]
        assert all(s + 2 * t >= 2 * len(w) for w, s, t in zip(subs, *ranks))
        assert ranks[0][-1] + 2 * ranks[1][-1] == 2 * len(B)
        possible = [
            [w for w, s in zip(subs, row) if len(w) == s == row[-1]] for row in ranks
        ]
        assert not any(
            all(int(x in i) + 2 * int(x in j) == 2 for x in B)
            for i in possible[0]
            for j in possible[1]
        )
        print(
            "weighted rank inequalities pass; integral weighted assignment fails", name
        )
    array = [[(i + j) % 4 for j in range(4)] for i in range(4)]
    assert all(
        any(
            array[i][j] == 3 for i in range(4) if i != row for j in range(4) if j != col
        )
        for row in range(4)
        for col in range(4)
    )
    print(
        "rank three padded cyclic square: all 16 row/column deletions retain the coloop"
    )


def physical():
    for k, kind in enumerate((2, 4, 16, 0, "Vamos")):
        count = 0
        for i, t in enumerate([(3, 3, 3, 3), (6, 8, 9), (8, 8, 9), (3, 7, 7)]):
            spec = plan((9, 9, 9), (3, 3)) if len(t) == 4 else plan(t)
            count += run_plan(spec, kind, 160 + k * 50 + i)
        count += run_plan(plan((1, 2, 3)), kind, 94 + k, all_subsets=True)
        count += run_plan(boundary(6, 8, 13), kind, 740 + k)
        t = (4, 1, 5)
        ms = (2, 4, 4)
        g = support(10, 1, ms)
        count += run_plan((t, 1, ms, g, allocation(*t, 1, ms, g)), kind, 900 + k)
        four(kind)
        tries = [ordinary_mixed(t, kind, 403 + k) for t in [(5, 5, 5), (9, 5, 7)]]
        assert all(tries) and count == 14
        print("ordinary coefficient-type examples", kind, tries, flush=True)
        print(
            "physical",
            kind,
            count,
            "three-type arrays; one four-type array",
            flush=True,
        )


if __name__ == "__main__":
    tests()
    weighted_obstruction()
    census()
    physical()
    assert integers.replay() == {
        (5, 5, 5): 1,
        (5, 7, 9): 1,
        (5, 9, 9): 169344,
        (11, 11, 11): 12,
    }
