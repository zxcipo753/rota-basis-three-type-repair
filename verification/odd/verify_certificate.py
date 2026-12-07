"""Construct and check the constant matrix coefficient and its actual legal placements."""

import argparse
from collections import Counter
from itertools import permutations
from math import factorial
import random
import resource
import sys
from balance import (
    Raw,
    check_legal,
    degree,
    extends,
    indices,
    mask,
    odd_shape,
    polytabloid_seeds,
    random_matrices,
    seed_inputs,
    star,
    tabloids,
    toggle,
    transferred,
)
from probes import GF


def bits(x):
    while x:
        b = x & -x
        yield b.bit_length() - 1
        x ^= b


def remainder(v, piv):
    while v and v.bit_length() in piv:
        v ^= piv[v.bit_length()]
    return v


def coefficient_certificate(n):
    k = (n + 1) // 2
    shape = odd_shape(k)
    tabs = tabloids(shape)
    tab_index = {t: i for i, t in enumerate(tabs)}
    # Standard tableaux are row-sorted and strictly increasing down each column.
    bases = []
    piv = {}
    for t in tabs:
        lines = [indices(row) for row in t]
        if any(
            any(a >= b for a, b in zip(upper, lower))
            for upper, lower in zip(lines, lines[1:])
        ):
            continue
        seeds = tuple(polytabloid_seeds(t))
        v = 0
        for z in seeds:
            for i, tab in enumerate(tabs):
                if extends(tab, z):
                    v ^= 1 << i
        r = remainder(v, piv)
        assert r
        piv[r.bit_length()] = r
        bases.append((seeds, set(bits(v))))
    assert len(bases) == degree(shape)
    readouts = sorted(h - 1 for h in piv)
    d = len(bases)
    # For each group element, build its matrix of coordinates in the tabloid space.
    # A readout is an ordinary tabloid coordinate, with the other n!-1 permutations independent.
    equations = {}
    for p in permutations(range(n)):
        maps = [0] * (1 << n)
        for x in range(1, len(maps)):
            low = x & -x
            maps[x] = maps[x ^ low] | (1 << p[low.bit_length() - 1])
        pre = [tab_index[tuple(maps[x] for x in tabs[t])] for t in readouts]
        # maps uses sigma^{-1}. All inverse permutations are visited too.
        coeff = 0
        for i, (_, supp) in enumerate(bases):
            coeff |= sum(1 << j for j, x in enumerate(pre) if x in supp) << (i * d)
        # Store right-hand side as the low bit; elimination sees only the variables.
        row = (coeff << 1) | 1
        row = remainder(row, equations)
        if row:
            assert row != 1, "constant function outside coefficient span"
            equations[row.bit_length()] = row
    solution = 1
    for h, row in sorted(equations.items()):
        if (row & solution).bit_count() & 1:
            solution |= 1 << (h - 1)
    assert all((row & solution).bit_count() % 2 == 0 for row in equations.values())
    pairs = set()
    for idx in bits(solution >> 1):
        i, j = divmod(idx, d)
        for seed in bases[i][0]:
            toggle(pairs, (tabs[readouts[j]], seed))
    # Independently re-read every permutation coefficient directly from the partial fillings.
    coeffs = Counter()
    for p in permutations(range(n)):
        maps = {
            x: mask(p[a] for a in indices(x)) for x in {a for t, z in pairs for a in t}
        }
        # Compute a scalar without using the previous echelon form or tableau bases.
        coeffs[
            sum(all(maps[tj] & zj == zj for tj, zj in zip(t, z)) for t, z in pairs) % 2
        ] += 1
    assert coeffs == {1: factorial(n)}
    print(
        f"n={n} shape={shape} Specht dimension={d} group-coefficient rank={len(equations)} "
        f"seed/readout pairs={len(pairs)} all {factorial(n)} permutation coefficients equal 1",
        flush=True,
    )
    return shape, pairs


def balanced_inputs(seed, shape):
    n = sum(shape)
    layouts = set()
    for labels in transferred(seed_inputs(seed), shape):
        check_legal([indices(x) for x in labels], n)
        toggle(layouts, labels)
    return layouts


def raw_check(n, shape, pairs, rng):
    # Process one seed/readout at a time. This also permits the larger rank-seven test.
    jobs = []
    for d in (1, 2, 4):
        f = GF(d)
        for x in random_matrices(f, n, rng):
            jobs.append(Raw(f, x))
    totals = [0] * len(jobs)
    amount = 0
    for t, z in sorted(pairs):
        out = star(t)
        layouts = balanced_inputs(z, shape)
        amount += len(layouts)
        for labels in layouts:
            for i, raw in enumerate(jobs):
                totals[i] ^= raw.value(out, labels)
    for i, raw in enumerate(jobs):
        assert totals[i] == raw.field.pow(raw.field.det(raw.x), (n - 1) // 2)
    print(
        f"n={n} raw complete certificate: {amount} legal determinants before cross-pair cancellations; "
        f"GF(2,4,16) [invertible, repeated row, repeated column] values {totals}",
        flush=True,
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("n", type=int, choices=(5, 7))
    ap.add_argument("--raw", action="store_true")
    args = ap.parse_args()
    shape, pairs = coefficient_certificate(args.n)
    if args.raw:
        raw_check(args.n, shape, pairs, random.Random(7729 + args.n))
    mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (
        1024**2 if sys.platform == "darwin" else 1024
    )
    assert mb < 512
    print(f"peak RSS {mb:.1f} MiB")


if __name__ == "__main__":
    main()
