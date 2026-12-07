"""Certified coverage and exhaustive necessary exclusions for the stated finite regions."""

from functools import lru_cache
from uv import candidates, find
from pathlib import Path
from itertools import permutations
from math import gcd
import json

HERE = Path(__file__).resolve().parent


def any_candidate(t):
    return next(
        (
            (p, l, ms)
            for p in sorted(set(permutations(t)))
            for l, ms in candidates(*p, True)
        ),
        None,
    )


@lru_cache(maxsize=8000)
def uv(t):
    return find(t, tries=12)


def arbitrary(t):
    x, y, z = t
    n = sum(t)
    if n % 2 == 0 or t == (1, 1, 1):
        return True
    if x == 1 and y != z:
        return True
    if z >= x + y:
        if x != y or x == 1 or x >= 4:
            return True
        if z >= 8:
            return True  # odd seeds and even block sizes; see the linear bound in the manuscript
    elif x >= 2 and z >= 2 * x:
        return True
    elif z >= 2 * x + 2:
        return True
    return bool(uv(t))


def field(t, gs):
    x, y, z = t
    return arbitrary(t) or y <= 6 or z >= x + y or gs.get(t) == 1


def census():
    from printed import PrintedTables

    paper = PrintedTables()

    records = json.loads((HERE.parent / "groups/mixed_witnesses.json").read_text())
    records += json.loads((HERE / "additional_integers.json").read_text())
    gs = {}
    for row in records:
        t = tuple(sorted(row["typ"]))
        gs[t] = gcd(gs.get(t, 0), row["value"])
    for x in range(1, 13):
        limit = max(2 * x + 2, 9)
        missing = [
            (x, y, z)
            for z in range(x, limit)
            for y in range(x, z + 1)
            if not arbitrary((x, y, z))
        ]
        assert not any(any_candidate(t) for t in missing)
        fm = [t for t in missing if not field(t, gs)]
        paper.minimum(x, missing, fm)
        print(
            "min",
            x,
            "matroid",
            [(y, z) for _, y, z in missing],
            "field",
            [(y, z) for _, y, z in fm],
        )
    for s in range(1, 13):
        miss = [a for a in range(1, 2 * s) if not field(tuple(sorted((a, s, s))), gs)]
        paper.conductor(s, miss)
        print(
            "equal pair",
            s,
            "field misses",
            miss,
            "first consecutive",
            1 + max(miss, default=0),
            "certified rank conductor",
            2 * s + (1 + max(miss) if miss else 0),
        )
    for s in (20, 24, 25, 28, 30, 32, 35, 36, 40):
        assert all(arbitrary(tuple(sorted((a, s, s)))) for a in range(1, 2 * s))
    print(
        "all positive first multiplicities in arbitrary matroids for s = 20,24,25,28,30,32,35,36,40"
    )
    for x in (14, 15, 16, 18, 20, 22, 24, 26, 28, 30):
        missing = [
            (y, z)
            for z in range(x, 2 * x)
            for y in range(x, z + 1)
            if not arbitrary((x, y, z))
        ]
        assert all(any_candidate((x, y, z)) is None for y, z in missing)
        assert missing == ([(22, 23)] if x == 22 else [])
        print("additional minimum", x, "matroid misses", missing, flush=True)
    ts = [
        (x, y, z)
        for x in range(1, 16)
        for y in range(x, 23)
        for z in range(y, 45)
        if x + y > z and (n := x + y + z) <= 45 and n % 2
    ]
    m = [t for t in ts if not uv(t)]
    assert all(any_candidate(t) is None for t in m)
    counts = (
        len(ts),
        sum(bool(find(t, tries=1)) for t in ts),
        len(ts) - len(m),
        sum(arbitrary(t) for t in ts),
        sum(field(t, gs) for t in ts),
    )
    assert counts == (406, 341, 352, 353, 370)
    print(
        "Odd strict triangles through rank 45: total, consecutive, switched, matroid, field:",
        *counts,
    )
    fixed = sum(bool(find(t, orientation="fixed", tries=12)) for t in ts)
    assert fixed == 320
    print("Fixed largest/smallest orientation among these triangles:", fixed)
