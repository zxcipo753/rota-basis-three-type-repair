"""Replay the exact integer witnesses from complementary minors and from local matchings."""

from collections import defaultdict
from functools import reduce
from math import gcd
from pathlib import Path
import json
from local_matchings import factors
from bounded_minors import coefficients, evaluate


def main():
    path = Path("mixed_witnesses.json")
    records = json.loads(path.read_text())
    groups = defaultdict(list)
    for r in records:
        a, b, c = r["typ"]
        n = a + b + c
        d = b + c
        assert len(r["rows"]) == n and len(r["columns"]) == d
        assert all(0 <= z < 1 << n for z in r["columns"] + r["rows"])
        assert all(mask.bit_count() == d for mask in r["rows"])
        assert all(sum(z >> j & 1 for z in r["rows"]) == d for j in range(n))
        tabs = coefficients(r)
        assert tabs == factors(r)
        v = evaluate(tabs, [b] * n)
        assert v == r["value"]
        reciprocal = [
            {J ^ m: w for m, w in tab.items()} for J, tab in zip(r["rows"], tabs)
        ]
        assert evaluate(reciprocal, [c] * n) == v
        assert (
            evaluate(tabs, [b] * n, 2) == v % 2
            and evaluate(tabs, [b] * n, 1000003) == v % 1000003
        )
        # Every 0/1 calculation embeds unchanged in GF(4) and GF(16).
        groups[tuple(sorted(r["typ"]))].append(v)
    assert len(records) == 40 and len(groups) == 18
    for t, vals in sorted(groups.items()):
        print(t, vals, "gcd", reduce(gcd, vals, 0), flush=True)
    print("dual exact replays", len(records), "types", len(groups))


if __name__ == "__main__":
    main()
