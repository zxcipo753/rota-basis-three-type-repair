"""Check the concrete positive and exterior-sign lifts of the published marked certificate."""

import json
from itertools import permutations
from pathlib import Path
from balance import check_legal, indices, mask

CERTIFICATE = Path(__file__).resolve().parents[1] / "marked" / "prefix.json"
N = 7


def det(mat):
    a = [list(row) for row in mat]
    sign, prev = 1, 1
    for i in range(len(a) - 1):
        p = next((j for j in range(i, len(a)) if a[j][i]), None)
        if p is None:
            return 0
        if i != p:
            a[i], a[p] = a[p], a[i]
            sign = -sign
        pivot = a[i][i]
        for j in range(i + 1, len(a)):
            for h in range(i + 1, len(a)):
                a[j][h] = (pivot * a[j][h] - a[j][i] * a[i][h]) // prev
        prev = pivot
    return sign * a[-1][-1]


def certificate():
    data = json.loads(CERTIFICATE.read_text())
    sources = set()
    for d in (1, 2, 4):
        for h in range(7):
            tab = [mask((d * i + h) % 7 for i in indices(x)) for x in range(128)]
            for row in data["sources"]:
                sources.add(tuple(sorted(tab[x] for x in row[:6])) + (tab[row[6]],))
    assert len(sources) == 12096
    for row in sources:
        check_legal(list(map(indices, row)), 7)
    target = tuple(data["targets"][0])
    check_legal(list(map(indices, target)), 7)
    return sources, target


def normals(x, target):
    ident = [tuple(int(i == j) for i in range(7)) for j in range(7)]
    cols = list(zip(*x))
    options = {}
    rows = {}
    for lab in range(128):
        if lab.bit_count() != 3:
            continue
        options[lab] = []
        for a, axes in enumerate(target):
            pre = [ident[i] for i in indices(axes)] + [cols[i] for i in indices(lab)]
            row = tuple(det(list(zip(*(pre + [e])))) for e in ident)
            rows[lab, a] = row
            for i, v in enumerate(row):
                if v:
                    options[lab].append((1 << a, 1 << i, v))
    return options, rows


def evaluate(x, sources, target):
    options, rows = normals(x, target)
    plain = alternating = direct = 0

    def add(j, used_a, used_k, val, axis_sign):
        nonlocal plain, alternating
        if j == 7:
            plain += val
            alternating += axis_sign * val
            return
        for ab, kb, z in opts[j]:
            if (ab & used_a) or (kb & used_k):
                continue
            # Inversions in the assigned outer determinant permutation.
            dk = (used_k >> kb.bit_length()).bit_count() & 1
            da = (used_a >> ab.bit_length()).bit_count() & 1
            add(
                j + 1,
                used_a | ab,
                used_k | kb,
                (-val if dk else val) * z,
                -axis_sign if da else axis_sign,
            )

    for word in sorted(sources):
        opts = [
            [opt for opt in options[lab] if (opt[0] == 64) == (j == 6)]
            for j, lab in enumerate(word)
        ]
        if any(not v for v in opts):
            continue
        prev = plain
        add(0, 0, 0, 1, 1)
        if direct < 3 and plain != prev:
            check = sum(
                det([rows[word[j], p[j]] for j in range(7)])
                for six in permutations(range(6))
                for p in (six + (6,),)
            )
            assert check == plain - prev
            direct += 1
    assert (plain - det(x) ** 3) % 2 == 0 and (alternating - det(x) ** 3) % 2 == 0
    return plain, alternating


def main():
    sources, target = certificate()
    print(
        "marked lift; first printed target", target, "sources", len(sources), flush=True
    )
    tests = []
    for perm in (
        (0, 1, 2, 3, 4, 5, 6),
        (1, 0, 2, 3, 4, 5, 6),
        (0, 2, 1, 3, 4, 5, 6),
        (3, 2, 0, 1, 5, 6, 4),
    ):
        x = [[int(i == j) for j in perm] for i in range(7)]
        tests.append(("permutation " + str(perm), x))
    for a, b in ((0, 1), (0, 4), (4, 6)):
        x = [[int(i == j) for j in range(7)] for i in range(7)]
        x[a][b] = x[b][a] = 1
        tests.append((f"singular all-ones block {a},{b}", x))
    values = []
    for name, x in tests:
        v, w = evaluate(x, sources, target)
        d = det(x)
        print(
            f"{name}: D={d}, positive={v} ({v % 4} mod 4), exterior-sign={w} ({w % 4} mod 4)",
            flush=True,
        )
        values.append((d, v, w))
    assert values[0] == (1, 1, -3) and values[2] == (-1, 1, 1)
    assert values[5] == (0, -6, -4)
    for m in (3, 5, 7):
        # Normal forms in (Z/4)[z]/(z**m-2) are indexed by powers below m.
        power = lambda d: (pow(2, d // m, 4), d % m)
        assert power(2 * m - 1) == (2, m - 1) and power(2 * m) == (0, 0)
    print(
        "positive lift half-error is nonzero at the singular test; abstract quotient ceiling checked"
    )


if __name__ == "__main__":
    main()
