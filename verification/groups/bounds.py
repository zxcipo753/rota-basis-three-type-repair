"""Finite triangle audit and exact conductors for the stated sets of rank generators."""

from itertools import permutations
from math import gcd
from pathlib import Path
import json
from weighted import skew_ok


def gcds():
    g = {}
    for r in json.loads(Path("mixed_witnesses.json").read_text()):
        t = tuple(sorted(r["typ"]))
        g[t] = gcd(g.get(t, 0), r["value"])
    return g


def mixed_groups(x, y, z):
    n = x + y + z
    return any(
        n % (u + v) == 0 and x // u <= n // (u + v) and y // v <= n // (u + v)
        for u in range(1, x + 1)
        if x % u == 0
        for v in range(1, y + 1)
        if y % v == 0
    )


old = {
    tuple(sorted(x))
    for x in [
        (5, 3, 5),
        (7, 3, 5),
        (5, 5, 5),
        (6, 4, 5),
        (8, 4, 5),
        (9, 4, 6),
        (7, 3, 7),
        (6, 3, 6),
        (7, 4, 5),
        (6, 5, 5),
    ]
}


def reason(t, gs, six=False):
    lo, mi, hi = t
    if mi <= 4:
        return "four-copy theorem"
    if hi >= lo + mi:
        return "dominance"
    if sum(t) % 2 == 0:
        return "even rank"
    if lo == 1:
        return "ordinary singleton"
    if any(mixed_groups(*p) for p in set(permutations(t))):
        return "equal-size groups"
    if any(skew_ok(*p) for p in set(permutations(t))):
        return "three groups"
    if t in old:
        return "mixed table"
    if gs.get(t) == 1:
        return "mixed certificate"
    if six and mi <= 6:
        return "six"
    return None


def conductor(gens):
    d = min(gens)
    ok = [True]
    streak = 0
    while streak < d:
        n = len(ok)
        v = any(n >= g and ok[n - g] for g in gens)
        ok.append(v)
        streak = streak + 1 if v else 0
    return len(ok) - d


def main():
    gs = gcds()
    uses = []
    total = 0
    for y in (5, 6):
        for x in range(1, y + 1):
            for z in range(y, x + y):
                t = x, y, z
                r = reason(t, gs)
                assert r, (t, "uncovered")
                if r == "mixed certificate":
                    uses.append(t)
                total += 1
    print(
        "strict triangles with middle 5 or 6:", total, "mixed certificates used", uses
    )
    for s in range(2, 16):
        d = 2 * s
        base = [d + 1] + list(range(d, 2 * d, 2))
        assert conductor(base) == 2 * d
        # s<=6 has all direct positive ranks, so one complete residue system.
        # s>=7 add known short odd ranks; extra even ranks are redundant above 2d.
        add = (
            [d + i for i in range(d)]
            if s <= 6
            else [
                d + i
                for i in (3, 5, 7)
                if reason(tuple(sorted((s, s, i))), gs, six=True)
            ]
        )
        c = conductor(base + add)
        print(
            "two-type and mixed blocks only: s",
            s,
            "conductor",
            c,
            "threshold",
            max(1, c - d),
        )
    for s in range(1, 51):
        for m in range(2 * s + 2, 2 * s + 69):
            assert skew_ok(m, s, m)
    for b in (3, 5):
        unresolved = [
            (b, m, m)
            for m in range(1, 2 * b + 2)
            if not reason(tuple(sorted((b, m, m))), gs, six=True)
        ]
        print("fixed first multiplicity", b, "small unresolved triples", unresolved)
    # All strict triangles with min<=3 outside the skew range form a finite set.
    for x in (1, 2, 3):
        for z in range(x, 2 * x + 2):
            for y in range(x, z + 1):
                assert reason((x, y, z), gs, six=True)


if __name__ == "__main__":
    main()
