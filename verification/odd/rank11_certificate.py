"""Verify a rank-eleven certificate using 693 standard tableaux and ten generators."""

from collections import deque
from functools import lru_cache
import json
from pathlib import Path
from balance import indices, mask, odd_shape, star

N = 11
SHAPE = odd_shape(6)
PATH = Path(__file__).with_name("rank11_certificate.json")


def standards():
    rows = [0] * len(SHAPE)
    counts = [0] * len(SHAPE)
    result = []

    def place(i):
        if i == N:
            result.append(tuple(rows))
            return
        for j, cap in enumerate(SHAPE):
            if counts[j] == cap or (j and counts[j] == counts[j - 1]):
                continue
            rows[j] ^= 1 << i
            counts[j] += 1
            place(i + 1)
            counts[j] -= 1
            rows[j] ^= 1 << i

    place(0)
    return result


def transform(p):
    return [mask(p[i] for i in indices(v)) for v in range(1 << N)]


def apply(cols, v):
    out = 0
    while v:
        bit = v & -v
        out ^= cols[bit.bit_length() - 1]
        v ^= bit
    return out


def reduce(v, piv):
    while v and v.bit_length() - 1 in piv:
        v ^= piv[v.bit_length() - 1]
    return v


def insert(v, piv):
    v = reduce(v, piv)
    if v:
        piv[v.bit_length() - 1] = v
    return v


class Coordinates:
    def __init__(self, cols):
        self.piv = {}
        self.tags = {}
        for j, col in enumerate(cols):
            v, tag = col, 1 << j
            while v:
                h = v.bit_length() - 1
                if h not in self.piv:
                    break
                v ^= self.piv[h]
                tag ^= self.tags[h]
            assert v
            h = v.bit_length() - 1
            self.piv[h], self.tags[h] = v, tag

    def decode(self, v):
        tag = 0
        while v:
            h = v.bit_length() - 1
            v ^= self.piv[h]
            tag ^= self.tags[h]
        return tag


class Specht:
    def __init__(self):
        self.rows = standards()
        self.dim = len(self.rows)
        assert self.dim == 693
        lines = [[indices(x) for x in row] for row in self.rows]
        # First column has six boxes. Second has four. Third has one.
        self.cols = [
            (mask(r[1] for r in t if len(r) >= 2), 1 << t[0][2]) for t in lines
        ]
        self.stdcols = [self.readout(*c) for c in self.cols]
        self.coords = Coordinates(self.stdcols)
        self.gen = []
        for i in range(N - 1):
            p = list(range(N))
            p[i], p[i + 1] = p[i + 1], p[i]
            tab = transform(p)
            self.gen.append(
                [self.coords.decode(self.readout(tab[a], tab[b])) for a, b in self.cols]
            )

    @lru_cache(None)
    def readout(self, second, third):
        # Each labelled entry's destination row fixes its place within its Young column.
        # The remaining six labels must then occupy the first column, one in each row.
        return sum(
            1 << i
            for i, t in enumerate(self.rows)
            if t[0] & third and all((z & second).bit_count() == 1 for z in t[:4])
        )

    def differences(self, v):
        piv = {}
        q = deque()

        def add(z):
            r = insert(z, piv)
            if r:
                q.append(r)

        for g in self.gen:
            add(apply(g, v) ^ v)
        while q:
            z = q.popleft()
            for g in self.gen:
                add(apply(g, z))
        return piv


def verify(module, v, readouts):
    assert v.bit_length() <= module.dim and readouts.bit_length() <= module.dim
    linear = sum(
        1 << j for j, z in enumerate(module.stdcols) if (readouts & z).bit_count() % 2
    )
    difference = module.differences(v)
    assert (v & linear).bit_count() % 2 == 1
    assert all((z & linear).bit_count() % 2 == 0 for z in difference.values())
    assert (module.dim, v.bit_count(), readouts.bit_count(), len(difference)) == (
        693,
        336,
        141,
        528,
    )
    for i in indices(readouts):
        star(module.rows[i])
    print(
        f"rank 11 verified: {module.dim} standard polytabloids; {v.bit_count()} source polytabloids; "
        f"{readouts.bit_count()} tabloid readouts; invariant difference space dimension {len(difference)}; "
        "all 39916800 permutation coefficients equal 1",
        flush=True,
    )


def main():
    module = Specht()
    data = json.loads(PATH.read_text())
    assert tuple(data["shape"]) == SHAPE
    verify(
        module,
        int(data["standard_polytabloids"], 16),
        int(data["tabloid_coordinates"], 16),
    )


if __name__ == "__main__":
    main()
