"""Forward swaps between the extreme levels of a full tight flag.

An array is stored by column. An entry is its zero-based flag level.
The row and level together identify its occurrence. No rank oracle is
used to choose an exchange. An optional observer can verify each swap.
"""

from collections import deque
from dataclasses import dataclass


def profiles(columns):
    n = len(columns)
    result = []
    for column in columns:
        counts = [0] * n
        for level in column:
            counts[level] += 1
        total = 0
        profile = []
        for count in counts[:-1]:
            total += count - 1
            profile.append(total)
        result.append(profile)
    return result


def excess(ds):
    bad = [c for c, profile in enumerate(ds) if max(profile, default=0) > 0]
    if not bad:
        assert all(v == 0 for profile in ds for v in profile)
        return None, frozenset()
    assert len(bad) == 1
    beta = bad[0]
    assert all(v in (0, 1) for v in ds[beta])
    return beta, frozenset(k for k, v in enumerate(ds[beta]) if v == 1)


def extreme_path(columns, ds, beta, low, high):
    # low and high denote *levels*, both zero-based, with high just above
    # the last excess threshold. ds is indexed by zero-based thresholds.
    n = len(columns)
    ends = {c for c in range(n) if ds[c][low] < 0 or ds[c][high - 1] < 0}
    out = [[] for _ in columns]
    for row, row_levels in enumerate(zip(*columns)):
        a = row_levels.index(low)
        b = row_levels.index(high)
        out[a].append((b, row))
    parent = {beta: None}
    queue = deque([beta])
    while queue:
        a = queue.popleft()
        if a in ends:
            path = []
            while a != beta:
                previous, row = parent[a]
                path.append((row, previous, a))
                a = previous
            return list(reversed(path))
        for b, row in out[a]:
            if b not in parent:
                parent[b] = a, row
                queue.append(b)
    raise AssertionError("neither endpoint owner is reachable")


@dataclass(frozen=True)
class Swap:
    round_no: int
    row: int
    source: int
    target: int
    low: int
    high: int
    excess_before: tuple
    excess_after: tuple


def repair(start, observe=None):
    """Return final columns and chronological swaps for a true tdef <= 1 input."""
    columns = [list(col) for col in start]
    n = len(columns)
    assert n > 0 and all(len(col) == n for col in columns)
    assert all(sorted(row) == list(range(n)) for row in zip(*columns))
    steps = []
    ds = profiles(columns)
    beta, ks = excess(ds)
    round_no = 0
    while ks:
        round_no += 1
        low, high = min(ks), max(ks) + 1
        interval = frozenset(range(low, high))
        path = extreme_path(columns, ds, beta, low, high)
        assert 1 <= len(path) <= n // 2
        for row, a, b in path:
            assert (beta, min(ks), max(ks) + 1) == (a, low, high)
            assert (columns[a][row], columns[b][row]) == (low, high)
            columns[a][row], columns[b][row] = high, low
            new_ds = profiles(columns)
            new_beta, new_ks = excess(new_ds)
            assert new_ks == interval - {k for k in interval if ds[b][k] < 0}
            assert new_beta is None or new_beta == b
            step = Swap(round_no, row, a, b, low, high, tuple(sorted(ks)), tuple(sorted(new_ks)))
            steps.append(step)
            if observe is not None:
                observe(columns, step)
            beta, ks = new_beta, new_ks
        assert not ks or max(ks) - min(ks) + 1 < high - low
        ds = profiles(columns)
    assert len(steps) <= (n // 2) * (n - 1)
    return columns, steps
