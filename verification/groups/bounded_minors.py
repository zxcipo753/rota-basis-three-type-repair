"""Independent sparse complementary-minor calculation with bounded caches."""

from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "placements"))
from minor_coefficients import separate
from matching_coefficients import multiply


def coefficients(r):
    a, b, c = r["typ"]
    cols = r["columns"]
    allterms = []

    @lru_cache(maxsize=18000)
    def det(rows, groups):
        if not groups:
            return 1
        gs = [i for i in range(b + c) if groups >> i & 1]
        g = min(gs, key=lambda i: (cols[i] & rows).bit_count())
        jpos = (groups & ((1 << g) - 1)).bit_count()
        opts = rows & cols[g]
        total = 0
        while opts:
            bit = opts & -opts
            opts ^= bit
            v = det(rows ^ bit, groups ^ (1 << g))
            total += -v if (jpos + (rows & (bit - 1)).bit_count()) % 2 else v
        return total

    for J in r["rows"]:
        items = [i for i in range(a + b + c) if J >> i & 1]
        tab = {}
        for el in combinations(range(b + c), b):
            chosen = sum(1 << items[i] for i in el)
            left = det(chosen, (1 << b) - 1)
            if left:
                val = left * det(J ^ chosen, ((1 << c) - 1) << b)
                if val:
                    tab[chosen] = (-1 if (sum(el) - b * (b - 1) // 2) % 2 else 1) * val
        allterms.append(tab)
    det.cache_clear()
    return allterms


def evaluate(tables, target, mod=0):
    parts = []
    for t in tables:
        if not t:
            return 0
        for f in separate(t):
            if mod:
                f = {k: v % mod for k, v in f.items() if v % mod}
            if not f:
                return 0
            parts.append(f)
    v = multiply(parts, target)
    return v % mod if mod else v
