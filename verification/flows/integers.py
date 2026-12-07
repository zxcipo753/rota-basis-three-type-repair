"""Replay the four additional families by signed complementary minors."""

import json
from math import gcd
from pathlib import Path
from local_matchings import bits

HERE = Path(__file__).resolve().parent


def replay():
    records = json.loads((HERE / "additional_integers.json").read_text())
    previous = json.loads((HERE.parent / "groups/mixed_witnesses.json").read_text())
    selected = {tuple(sorted(r["typ"])) for r in records}
    out = {}
    for r in previous:
        t = tuple(sorted(r["typ"]))
        if t in selected:
            out[t] = gcd(out.get(t, 0), r["value"])
    assert len(records) == 12 and len(selected) == 4
    for r in records:
        t = tuple(sorted(r["typ"]))

        n = sum(t)
        d = sum(r["typ"][1:])
        assert len(r["rows"]) == n and len(r["columns"]) == d
        assert all(0 <= m < 1 << n and m.bit_count() == d for m in r["rows"])
        assert all(sum(m >> j & 1 for m in r["rows"]) == d for j in range(n))
        from arithmetic import Ring
        from local_matchings import factors
        from bounded_minors import evaluate

        F = Ring(0)
        tabs = []
        for J in r["rows"]:
            opts = {0}
            for col in r["columns"][: r["typ"][1]]:
                opts = {m | (1 << i) for m in opts for i in bits((J & col) & ~m)}
            letters = list(bits(J))
            loc = {x: i for i, x in enumerate(letters)}
            tab = {}
            left = r["typ"][1]
            for mask in opts:
                ids = list(bits(mask))
                other = list(bits(J ^ mask))
                minor = lambda gg, rows: F.det(
                    [[(col >> i) & 1 for i in rows] for col in gg]
                )
                z = minor(r["columns"][:left], ids) * minor(r["columns"][left:], other)
                if z:
                    tab[mask] = (-1) ** (
                        (sum(loc[i] for i in ids) - left * (left - 1) // 2) % 2
                    ) * z
            tabs.append(tab)
        assert tabs == factors(r)
        assert evaluate(tabs, [r["typ"][1]] * n) == r["value"]
        out[t] = gcd(out.get(t, 0), r["value"])
    print("mixed exact matching and factor replay", out, flush=True)
    return out
