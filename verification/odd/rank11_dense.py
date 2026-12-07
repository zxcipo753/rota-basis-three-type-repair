"""Evaluate every masked determinant in the supplied rank-eleven certificate by exact distributivity."""

import json
from random import Random
import resource
import sys
from balance import indices, polytabloid_seeds, random_matrices, toggle
from probes import GF
from rank11_certificate import PATH, standards


def expand():
    data = json.loads(PATH.read_text())
    rows = standards()
    sources = set()
    for i in indices(int(data["standard_polytabloids"], 16)):
        for f in polytabloid_seeds(rows[i]):
            toggle(sources, f)
    reads = [rows[i] for i in indices(int(data["tabloid_coordinates"], 16))]
    seeds = sorted(sources)
    all_bits = (1 << len(seeds)) - 1
    allowed = [[all_bits] * 11 for _ in range(6)]
    for i, seed in enumerate(seeds):
        for g, row in enumerate(seed):
            for j in indices(row):
                for t in range(6):
                    if t != g:
                        allowed[t][j] ^= 1 << i
    return reads, allowed, len(seeds)


def evaluate(field, x, reads, allowed, width):
    n = len(x)
    d = field.k
    all_bits = (1 << width) - 1
    packed = [
        [(a * sum(1 << (width * i) for i in range(d))) for a in row] for row in allowed
    ]
    # Each bit lane holds one seed. Multiplication by any fixed scalar is binary-linear.
    shifts = [[] for _ in range(field.q)]
    for a in range(2, field.q):
        by_shift = {}
        for j in range(d):
            for k in indices(field.mul(a, 1 << j)):
                by_shift[k - j] = by_shift.get(k - j, 0) | (all_bits << (j * width))
        shifts[a] = [(h * width, lanes) for h, lanes in by_shift.items()]

    def scale(v, a):
        if a == 1:
            return v
        out = 0
        for shift, part in shifts[a]:
            if shift < 0:
                out ^= (v & part) >> (-shift)
            else:
                out ^= (v & part) << shift
        return out

    full = (1 << n) - 1
    avail = [[(1 << j, j) for j in indices(full ^ s)] for s in range(full)]
    sizes = [i.bit_count() for i in range(full)]
    sums = 0
    for p in reads:
        rowmask = [None] * n
        for g, group in enumerate(p):
            for r in indices(group):
                rowmask[r] = packed[g]
        dp = [0] * (full + 1)
        dp[0] = all_bits
        for used in range(full):
            v = dp[used]
            if not v:
                continue
            r = sizes[used]
            for b, j in avail[used]:
                a = x[r][j]
                if a:
                    dp[used | b] ^= scale(v, a) & rowmask[r][j]
        sums ^= dp[-1]
    return sum(
        (((sums >> (j * width)) & all_bits).bit_count() % 2) << j for j in range(d)
    )


def main():
    reads, allowed, width = expand()
    print(
        f"rank 11: {len(reads)} readouts x {width} partial fillings = {len(reads) * width} masked determinants per matrix",
        flush=True,
    )
    rng = Random(501607)
    for d in (1, 2, 4):
        field = GF(d)
        values = []
        for x in random_matrices(field, 11, rng)[:2]:
            det = field.det(x)
            val = evaluate(field, x, reads, allowed, width)
            assert val == det
            placement = field.mul(field.pow(det, 4), val)
            assert placement == field.pow(det, 5)
            values.append((val, placement))
        print(
            f"GF({field.q}) (masked sum, placement sum), invertible/singular: {values}",
            flush=True,
        )
    mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (
        1024**2 if sys.platform == "darwin" else 1024
    )
    assert mb < 512
    print(f"peak RSS {mb:.1f} MiB")


if __name__ == "__main__":
    main()
