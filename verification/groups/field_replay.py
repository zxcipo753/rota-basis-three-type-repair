"""Realize each binary certificate at non-binary row-scaled auxiliary matrices as well."""

from pathlib import Path
from arithmetic import Ring, power
from bounded_minors import coefficients, evaluate
import json


def mulall(R, items):
    z = 1
    for x in items:
        z = R.mul(z, x)
    return z


if __name__ == "__main__":
    records = json.loads(Path("mixed_witnesses.json").read_text())
    for q in (4, 16):
        R = Ring(q)
        count = 0
        for r in records:
            a, b, c = r["typ"]
            n = a + b + c
            d = b + c
            cols = r["columns"]
            w = [1 + j % (q - 1) for j in range(n)]
            # Local minors are homogeneous of degree one in each row in J.
            # Check their scaling on a nonzero integer term of every neighborhood.
            tabs = coefficients(r)
            scalars = []
            for J, tab in zip(r["rows"], tabs):
                S = next(iter(tab))
                I = [j for j in range(n) if S >> j & 1]
                H = [j for j in range(n) if (J ^ S) >> j & 1]

                def block(ids, gs):
                    return R.det(
                        tuple(
                            tuple(w[j] if cols[g] >> j & 1 else 0 for j in ids)
                            for g in gs
                        )
                    )

                term = R.mul(block(I, range(b)), block(H, range(b, d)))
                scalar = mulall(R, [w[j] for j in range(n) if J >> j & 1])
                scalars.append(scalar)
                assert term == R.mul(tab[S] % 2, scalar)
                count += 1
            scaled = R.mul(evaluate(tabs, [b] * n, 2), mulall(R, scalars))
            assert scaled == R.mul(r["value"] % 2, power(R, mulall(R, w), d))
        print(
            "scaled mixed witnesses GF",
            q,
            "records",
            len(records),
            "local terms checked",
            count,
        )
