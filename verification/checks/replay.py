"""Reconstruct the legacy fullflag and fffail samples and verify the forward proof.

Usage: python3 -B replay.py /path/to/original/workspace > verification.json
Only the generator and its old adjacent-level classifier are imported. The
new repair and the rank check below are independent of the old path search.
"""

import json
import random
import sys
from collections import Counter
from dataclasses import asdict
from itertools import combinations
from pathlib import Path

from flag_repair import excess, profiles, repair


def graphic_rank(vectors, n):
    parent = list(range(n + 1))

    def root(x):
        while parent[x] != x:
            x = parent[x]
        return x

    total = 0
    for bits in vectors:
        ends = [j + 1 for j in range(n) if bits & (1 << j)]
        if len(ends) == 1:
            ends.append(0)
        assert len(ends) == 2
        a, b = map(root, ends)
        if a != b:
            parent[a] = b
            total += 1
    return total


def binary_rank(vectors, n):
    matrix = list(vectors)
    rank = 0
    for j in range(n):
        pivot = next((i for i in range(rank, len(matrix)) if matrix[i] & (1 << j)), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        for i in range(rank + 1, len(matrix)):
            if matrix[i] & (1 << j):
                matrix[i] ^= matrix[rank]
        rank += 1
    return rank


def verify(start, row_vectors, rank):
    n = len(start)

    def ranks(cols):
        return [rank([row_vectors[r][level] for r, level in enumerate(col)], n) for col in cols]

    initial = ranks(start)
    assert n * n - sum(initial) == 1

    def observe(cols, step):
        rs = ranks(cols)
        assert rs[step.source] == n
        assert all(v == n for c, v in enumerate(rs) if c != step.target)
        assert n - rs[step.target] == bool(step.excess_after)

    final, steps = repair(start, observe)
    assert ranks(final) == [n] * n
    return steps


def histograms():
    return {key: Counter() for key in ("swaps_to_zero", "rounds_to_zero", "swaps_to_first_narrowing")}


def record(hist, steps):
    hist["swaps_to_zero"][len(steps)] += 1
    hist["rounds_to_zero"][steps[-1].round_no] += 1
    hist["swaps_to_first_narrowing"][sum(s.round_no == 1 for s in steps)] += 1


def old_blockages(start, row_vectors, rank):
    """Shortest new circuit containing the inserted entry in a rank-losing column."""
    n = len(start)
    ds = profiles(start)
    beta, ks = excess(ds)
    sizes = Counter()
    witness = None

    def vectors(col):
        return [row_vectors[r][level] for r, level in enumerate(col)]

    def first_failure(path, u):
        nonlocal witness
        cur = [col.copy() for col in start]
        for row, a, b in reversed(path):
            before = [rank(vectors(cur[c]), n) for c in (a, b)]
            cur[a][row], cur[b][row] = cur[b][row], cur[a][row]
            if sum(n - rank(vectors(col), n) for col in cur) <= 1:
                continue
            new_circuits = []
            for c, old_rank in zip((a, b), before):
                vs = vectors(cur[c])
                if rank(vs, n) >= old_rank:
                    continue
                candidates = [r for r in range(n) if r != row]
                for length in range(1, n):
                    found = False
                    for subset in combinations(candidates, length):
                        value = vs[row]
                        for r in subset:
                            value ^= vs[r]
                        if value == 0:
                            new_circuits.append((length + 1, c, (row,) + subset))
                            found = True
                            break
                    if found:
                        break
            length, c, circuit = min(new_circuits)
            sizes[length] += 1
            if witness is None or length > witness["length"]:
                witness = dict(level_zero_based=u, forward_arcs=path, failed_swap=(row, a, b),
                               column=c, circuit_rows=circuit, length=length)
            return
        raise AssertionError("old path succeeded on an input marked blocked")

    for u in sorted(ks):
        owner = next(c for c in range(n) if ds[c][u] == -1)
        adj = [[] for _ in range(n)]
        for row, levels in enumerate(zip(*start)):
            a, b = levels.index(u), levels.index(u + 1)
            adj[a].append((row, a, b))
        todo = [(beta, [], {beta})]
        while todo:
            c, path, visited = todo.pop()
            if c == owner:
                first_failure(path, u)
                continue
            for arc in adj[c]:
                dest = arc[2]
                if dest not in visited:
                    todo.append((dest, path + [arc], visited | {dest}))
    assert sizes
    return sizes, witness


def run(source):
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(source))
    from r3.fullflag import FF, build1

    def read_records(name):
        with (source / "results" / "r3" / (name + ".jsonl")).open() as f:
            return [json.loads(line) for line in f if line.strip()]

    def group(d):
        return d["family"], d["n"], d["seed"]

    fail_records = {group(d): d for d in read_records("fffail")}
    summary = {"all": histograms(), "old_blocked_252": histograms(), "fffail_192": histograms(),
               "legacy_monotone_progress": Counter(), "sample_groups": [],
               "swaps_verified": 0, "fffail_swaps_verified": 0, "explicit_fffail_examples": 0,
               "old_path_min_new_circuit_size": Counter(), "old_failure_types_by_state": Counter()}
    best = None
    max_increase = None
    longest_circuit = None
    for data in read_records("fullflag"):
        fam, n, seed = group(data)
        old = fail_records.get(group(data))
        rng = random.Random(seed * 100 + n)
        rows, oracle = build1(n, fam, rng)
        ff = FF(n, rows, oracle)
        row_vectors = [[oracle.data[e] for e in row] for row in rows]
        rank = graphic_rank if fam == "graphflag" else binary_rank
        assert all(rank(row, n) == n and [v.bit_length() for v in row] == list(range(1, n + 1))
                   for row in row_vectors)
        solutions = [p for p in (ff.anneal0(rng) for _ in range(4)) if p is not None]
        assert solutions and len(solutions) == data["decs"]
        seen = set()
        blocked = 0
        examples = []
        for attempt in range(data["states"] * 30):
            if len(seen) == data["states"]:
                break
            start, defect = ff.walk(rng, rng.choice(solutions), rng.choice([3, 10, 50, 300, 3000]))
            key = ff.key(start)
            if defect != 1 or key in seen:
                continue
            seen.add(key)
            steps = verify(start, row_vectors, rank)
            record(summary["all"], steps)
            summary["swaps_verified"] += len(steps)
            candidate, info = ff.kempe_round(start)
            assert info["tried"] <= 4000
            if candidate is not None:
                continue
            blocked += 1
            record(summary["old_blocked_252"], steps)
            if len(examples) < 3:
                examples.append(start)
            if old is None:
                continue
            record(summary["fffail_192"], steps)
            summary["fffail_swaps_verified"] += len(steps)
            increase = max(len(s.excess_after) - len(s.excess_before) for s in steps)
            trace = {"family": fam, "n": n, "seed": seed, "sample_number": len(seen),
                     "row_vectors": row_vectors, "columns_zero_based_levels": start,
                     "steps_zero_based": [asdict(s) for s in steps]}
            sizes, obstruction = old_blockages(start, row_vectors, rank)
            assert sum(sizes.values()) == info["tried"]
            summary["old_path_min_new_circuit_size"].update(sizes)
            if min(sizes) > 2:
                kind = "only_longer"
            elif max(sizes) == 2:
                kind = "only_parallel"
            else:
                kind = "both_across_paths"
            summary["old_failure_types_by_state"][kind] += 1
            if longest_circuit is None or obstruction["length"] > longest_circuit["old"]["length"]:
                longest_circuit = dict(old=obstruction, new=trace)
            if best is None or len(steps) > len(best["steps_zero_based"]):
                best = trace
            if max_increase is None or increase > max_increase[0]:
                max_increase = increase, trace

        assert len(seen) == data["states"] and blocked == data["kempe_round_fail"]
        assert examples == [ex["pos"] for ex in data["fail_examples"]]
        if old is not None:
            assert old["states"] == len(seen) and old["kempe_fail"] == blocked
            assert examples == [ex["pos"] for ex in old["examples"]]
            summary["explicit_fffail_examples"] += len(examples)
            summary["legacy_monotone_progress"].update(old["type_patterns"])
        summary["sample_groups"].append({"family": fam, "n": n, "seed": seed, "states": len(seen),
                                         "old_blocked": blocked, "in_fffail": old is not None})
    summary["longest_fffail_trace"] = best
    summary["largest_single_step_K_increase"] = max_increase
    summary["old_long_circuit_and_new_repair"] = longest_circuit
    return summary


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1]).resolve()), indent=2, ensure_ascii=False))
