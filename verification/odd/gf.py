#!/usr/bin/env python3
"""Tiny GF(2^k) arithmetic + determinants, and the *definitional* placement determinant.

Placement: columns j = 0..n-1, axis set A_j (m indices), label set L_j (m indices).
Normal row j:  v_j(e_k) = det[ e_{A_j} | X_{L_j} | e_k ]   (n x n determinant),
D_{A,L}(X) = det( v_j(e_k) )_{j,k}.
Everything is in characteristic 2, so signs are irrelevant.
"""

IRRED = {
    1: 0b11,
    2: 0b111,
    3: 0b1011,
    4: 0b10011,
    5: 0b100101,
    6: 0b1000011,
    8: 0b100011011,
}


class GF:
    def __init__(self, k):
        self.k = k
        self.q = 1 << k
        if k == 1:
            self.exp = [1, 1]
            self.log = [None, 0]
            return
        poly = IRRED[k]

        # find a generator by brute force
        def mul_raw(a, b):
            r = 0
            while b:
                if b & 1:
                    r ^= a
                b >>= 1
                a <<= 1
                if a >> k & 1:
                    a ^= poly
            return r

        for g in range(2, self.q):
            x = 1
            seen = 0
            for _ in range(self.q - 1):
                x = mul_raw(x, g)
                seen += 1
                if x == 1:
                    break
            if seen == self.q - 1:
                break
        self.exp = [1] * (2 * self.q)
        self.log = [None] * self.q
        x = 1
        for i in range(self.q - 1):
            self.exp[i] = x
            self.log[x] = i
            x = mul_raw(x, g)
        for i in range(self.q - 1, 2 * self.q):
            self.exp[i] = self.exp[i - (self.q - 1)]

    def mul(self, a, b):
        if a == 0 or b == 0:
            return 0
        if self.k == 1:
            return 1
        return self.exp[self.log[a] + self.log[b]]

    def inv(self, a):
        if self.k == 1:
            return 1
        return self.exp[(self.q - 1 - self.log[a]) % (self.q - 1)]

    def pow(self, a, e):
        r = 1
        for _ in range(e):
            r = self.mul(r, a)
        return r

    def det(self, M):
        """determinant of a square matrix (list of lists) over GF(2^k)."""
        M = [row[:] for row in M]
        n = len(M)
        d = 1
        for c in range(n):
            p = None
            for r in range(c, n):
                if M[r][c]:
                    p = r
                    break
            if p is None:
                return 0
            if p != c:
                M[c], M[p] = M[p], M[c]
            d = self.mul(d, M[c][c])
            iv = self.inv(M[c][c])
            for r in range(c + 1, n):
                if M[r][c]:
                    f = self.mul(M[r][c], iv)
                    Mr = M[r]
                    Mc = M[c]
                    for t in range(c, n):
                        if Mc[t]:
                            Mr[t] ^= self.mul(f, Mc[t])
        return d

    def rand_matrix(self, n, rng):
        return [[rng.randrange(self.q) for _ in range(n)] for _ in range(n)]


def placement_det(F, X, A, L):
    """Definitional D_{A,L}(X).  A, L: lists of index lists (each of length m)."""
    n = len(X)
    N = []
    for j in range(n):
        row = []
        base_cols = []
        for a in A[j]:
            col = [0] * n
            col[a] = 1
            base_cols.append(col)
        for l in L[j]:
            base_cols.append([X[i][l] for i in range(n)])
        for k in range(n):
            ek = [0] * n
            ek[k] = 1
            cols = base_cols + [ek]
            Mx = [[cols[c][r] for c in range(n)] for r in range(n)]
            row.append(F.det(Mx))
        N.append(row)
    return F.det(N)


def bits(mask, n):
    return [i for i in range(n) if mask >> i & 1]
