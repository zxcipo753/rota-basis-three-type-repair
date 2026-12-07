"""Recursive even-rank strategy when a specified known type exceeds half the rank."""

from arithmetic import Ring, identity, basis
from weighted import weights, linear, row_factor
from matroid_bundles import partition
from random import Random


def strategy(A, B, a, b, c, ind):
    n = len(A)

    def leaf(prefix):
        def finish(C):
            return partition([(x, j) for x in C for j in range(c)], prefix, ind)

        return prefix, finish

    if not a or not b:
        known, freq = (A, a) if a else (B, b)
        return leaf([[known[(i + j) % n] for j in range(freq)] for i in range(n)])
    if max(a, b) <= n // 2:
        frame = A + B
        plan = weights(a, b, c, lambda L: ind(tuple(frame[x] for x in L)), (1, 1))
        return leaf([[frame[x] for x in P] for P in plan])
    if b > a:
        return strategy(B, A, b, a, c, ind)
    d = b + c
    k = d + (d % 2)
    blocks = [A[:k], A[k:]]
    outside = [blocks[1], blocks[0]]

    def split(bas):
        return partition([(x, 0) for x in bas], outside, ind)

    small_B = split(B)
    allpref = []
    ends = []
    for J, K, bb in zip(blocks, outside, small_B):

        def local(z, K=K):
            return ind(tuple(K) + tuple(z))

        pref, end = strategy(J, bb, len(J) - d, b, c, local)
        allpref.extend([K + sub for sub in pref])
        ends.append(end)

    def finish(C):
        res = []
        for end, cc in zip(ends, split(C)):
            res.extend(end(cc))
        return res

    return allpref, finish


if __name__ == "__main__":
    rng = Random(93)
    for q in (0, 2, 4, 16, 1000003):
        R = Ring(q)
        for a, b, c in ((7, 1, 2), (8, 1, 3), (1, 9, 2), (13, 2, 1)):
            n = a + b + c
            AB = identity(n) + basis(R, n, rng)
            known_ind = linear(R, AB)
            P, finish = strategy(
                list(range(n)), list(range(n, 2 * n)), a, b, c, known_ind
            )
            # The same prefix must be completable for each supplied basis.
            for C in (identity(n), basis(R, n, rng)):
                ind = linear(R, AB + C)
                # Local contraction oracles consult ground labels on arrival.
                Q, end = strategy(list(range(n)), list(range(n, 2 * n)), a, b, c, ind)
                assert P == Q
                zz = end(list(range(2 * n, 3 * n)))
                assert all(len(x + y) == n and ind(tuple(x + y)) for x, y in zip(P, zz))
                for t, ks in ((0, a), (1, b), (2, c)):
                    row_factor(
                        [[z for z in x + y if z // n == t] for x, y in zip(P, zz)], ks
                    )
        print("arbitrary designated last type", q, "8 physical arrays")
