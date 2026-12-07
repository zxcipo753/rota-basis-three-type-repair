"""Small exact field and determinant routines. Columns are tuples."""

from fractions import Fraction


class Ring:
    def __init__(self, order):
        self.q = order
        self.binary = order in (2, 4, 16)
        self.poly = {2: 3, 4: 7, 16: 19}.get(order)

    def add(self, a, b):
        if self.binary:
            return a ^ b
        return (a + b) % self.q if self.q else a + b

    def neg(self, a):
        if self.binary:
            return a
        return -a % self.q if self.q else -a

    def mul(self, a, b):
        if self.binary:
            z = 0
            while b:
                if b & 1:
                    z ^= a
                b >>= 1
                a <<= 1
                if a & self.q:
                    a ^= self.poly
            return z
        return a * b % self.q if self.q else a * b

    def inv(self, a):
        if self.binary:
            return next(b for b in range(1, self.q) if self.mul(a, b) == 1)
        return pow(a, -1, self.q) if self.q else Fraction(1, a)

    def sign(self, value, s):
        return self.neg(value) if s < 0 else value

    def det(self, cols):
        n = len(cols)
        if not n:
            return 1
        a = [list(col) for col in cols]
        if not self.q:
            # Fraction-free Bareiss on the transpose.
            den, sgn = 1, 1
            for j in range(n - 1):
                k = next((i for i in range(j, n) if a[i][j]), None)
                if k is None:
                    return 0
                if k != j:
                    a[k], a[j] = a[j], a[k]
                    sgn = -sgn
                for i in range(j + 1, n):
                    for l in range(j + 1, n):
                        a[i][l] = (a[j][j] * a[i][l] - a[i][j] * a[j][l]) // den
                den = a[j][j]
            return sgn * a[-1][-1]
        out = 1
        for j in range(n):
            k = next((i for i in range(j, n) if a[i][j]), None)
            if k is None:
                return 0
            if k != j:
                a[k], a[j] = a[j], a[k]
                out = self.neg(out)
            pivot = a[j][j]
            out = self.mul(out, pivot)
            inv = self.inv(pivot)
            for i in range(j + 1, n):
                t = self.neg(self.mul(a[i][j], inv))
                if t:
                    for l in range(j + 1, n):
                        a[i][l] = self.add(a[i][l], self.mul(t, a[j][l]))
        return out


def sign(seq):
    return (-1) ** sum(x > y for i, x in enumerate(seq) for y in seq[i + 1 :])


def random_matrix(R, n, rng):
    return tuple(
        tuple(rng.randrange(R.q) if R.q else rng.randrange(-2, 3) for i in range(n))
        for j in range(n)
    )


def basis(R, n, rng):
    while True:
        a = random_matrix(R, n, rng)
        if R.det(a):
            return a


def pick(cols, labels):
    return tuple(cols[i] for i in labels)


def identity(n):
    return tuple(tuple(int(i == j) for i in range(n)) for j in range(n))


def minor(R, cols, rows, labels):
    return R.det(tuple(tuple(cols[j][i] for i in rows) for j in labels))


def power(R, a, e):
    v = 1
    for _ in range(e):
        v = R.mul(v, a)
    return v
