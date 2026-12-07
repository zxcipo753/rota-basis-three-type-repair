"""Compare the typeset finite census and coefficient table to the computed values."""

import json
import re
from math import gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


class PrintedTables:
    def __init__(self):
        tex = (ROOT / "paper/main.tex").read_text("ascii")
        body = tex.split(r"\label{tab:minima}")[1].split(r"\bottomrule")[0]
        self.rows = {
            int(b): (m, f)
            for b, m, f in re.findall(r"^(\d+)&([^&\n]+)&(.+?)\\\\$", body, re.M)
        }
        assert set(self.rows) == set(range(1, 13))
        self.eleven = []
        block = tex.split("For \\(b=11\\) the list")[1].split(r"\end{array}")[0]
        for z, ys, w, xs in re.findall(r"^(\d+)&([\d,]+)&(\d+)&([\d,]+)", block, re.M):
            for end, values in ((z, ys), (w, xs)):
                self.eleven.extend((int(y), int(end)) for y in values.split(","))
        block = tex.split(r"\label{cor:conduct}")[1].split(r"\end{array}")[0]
        self.starts = list(
            map(int, re.search(r"t\\text{ from}((?:&\d+)+)", block)[1][1:].split("&"))
        )
        self.ranks = re.search(r"\\text{rank conductor \(including }t=0\\text{\)}&([^\n]+)", block)[1].split("&")
        self.check_coefficients(tex)

    def minimum(self, b, missing, field_missing):
        def pairs(cell):
            return [(int(y), int(z)) for y, z in re.findall(r"\((\d+),(\d+)\)", cell)]

        matroid, field = self.rows[b]
        expected = self.eleven if b == 11 else pairs(matroid)
        assert sorted(expected) == sorted((y, z) for _, y, z in missing)
        if field.startswith("Same"):
            known = set(pairs(field))
            expected = [pair for pair in expected if pair not in known]
        else:
            expected = pairs(field)
        assert sorted(expected) == sorted((y, z) for _, y, z in field_missing)

    def conductor(self, s, gaps):
        column = max(0, s - 6)
        start = max(gaps, default=0) + 1
        rank = 2 * s + (start if gaps else 0)
        assert start == self.starts[column]
        assert rank == (
            2 * s if self.ranks[column] == "2s" else int(self.ranks[column])
        )

    @staticmethod
    def check_coefficients(tex):
        block = tex.split("Sorted triple & Gcd & Signed coefficient evaluations")[
            1
        ].split(r"\bottomrule")[0]
        records = []
        for file in ("groups/mixed_witnesses.json", "flows/additional_integers.json"):
            records += json.loads((ROOT / "verification" / file).read_text())
        rows = re.findall(r"\\\(\(([\d,]+)\)\\\)&(\d+)&\\\(([^)]*)\\\)", block)
        assert len(rows) == 13
        for key, divisor, values in rows:
            typ = tuple(map(int, key.split(",")))
            stored = [r["value"] for r in records if tuple(sorted(r["typ"])) == typ]
            entries = list(map(int, re.findall(r"-?\d+", values)))
            assert set(entries) <= set(stored)
            assert gcd(*entries) == gcd(*stored) == int(divisor)
