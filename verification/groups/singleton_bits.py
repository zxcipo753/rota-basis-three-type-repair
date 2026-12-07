"""Exact balanced mixed coefficient in characteristic two by binary polynomial arithmetic."""

from random import Random
from itertools import combinations
from arithmetic import Ring
from singleton_ordinary import local_factors, contract


def coefficient(R, m, U):
    if m > 3:
        raise ValueError("Use the bounded C++ implementation for rank eleven")

    n = 2 * m + 1
    factors = local_factors(R, U, m)
    dims = n - 1
    base = m + 1
    code = [base**j for j in range(dims)]
    size = base**dims
    width = R.q.bit_length() - 1
    weight = sum(code)

    def packed(ff, reverse):
        planes = [1] + [0] * (width - 1)
        for factor in ff:
            new = [0] * width
            for S, v in factor:
                shift = sum(code[j] for j in S if j < dims)
                if reverse:
                    shift = weight - shift
                for i, x in enumerate(planes):
                    u = R.mul(v, 1 << i)
                    z = x << shift
                    for t in range(width):
                        if u >> t & 1:
                            new[t] ^= z
            planes = new
        return planes

    # Sparse factors nearest the ends make the intermediate polynomials cheaper.
    ordered = sorted(factors, key=len)
    mid = ordered[0]
    left = packed(ordered[1::2], False)
    right = packed(ordered[2::2], True)
    sieve = []
    for stride in code:
        block = (1 << (m * stride)) - 1
        period = base * stride
        repetitions = size // period
        pattern = block
        length = 1
        while length * 2 <= repetitions:
            pattern |= pattern << (length * period)
            length *= 2
        if length < repetitions:
            pattern |= (pattern & ((1 << ((repetitions - length) * period)) - 1)) << (
                length * period
            )
        sieve.append(pattern)
    result = 0
    for S, v in mid:
        items = [j for j in S if j < dims]
        mask = None
        for j in items:
            mask = sieve[j] if mask is None else mask & sieve[j]
        shift = sum(code[j] for j in items)
        for i, x in enumerate(left):
            z = (x if mask is None else x & mask) << shift
            for t, y in enumerate(right):
                if (z & y).bit_count() % 2:
                    result ^= R.mul(v, R.mul(1 << i, 1 << t))
    return result


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("m", type=int)
    ap.add_argument("q", type=int)
    ap.add_argument("first", type=int)
    ap.add_argument("count", type=int)
    args = ap.parse_args()
    m = args.m
    R = Ring(args.q)
    for seed in range(args.first, args.first + args.count):
        gen = Random(seed)
        U = [[gen.randrange(R.q) for g in range(2 * m)] for j in range(2 * m + 1)]
        z = coefficient(R, m, U)
        if m <= 3:
            raw = local_factors(R, U, m)
            assert z == contract(
                R, [[(S, v, 1) for S, v in f] for f in raw], [m] * (2 * m + 1)
            )
        print("singleton axes", m, R.q, seed, z, flush=True)
