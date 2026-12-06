"""Check the strict-opening decision on all flagless binary rank-four pairs."""
from collections import Counter
from itertools import combinations, permutations
import json
from switches import rank, edges_of, tight_masks, double_graphs, deficit, swap, push, omission


def all_majors(om, axes):
    allowed = [tuple(x for x in axes if not x & p) for p in om]
    for first in permutations(axes):
        if any(x not in pair for x, pair in zip(first, allowed)):
            continue
        second = tuple(pair[0] ^ pair[1] ^ x for x, pair in zip(first, allowed))
        if first <= second and set(second) == set(axes):
            yield (first, second)


def graphic_tree(B):
    # All three tree shapes on five vertices, with every assignment of coordinate labels.
    for raw in (((0,1),(0,2),(0,3),(0,4)), ((0,1),(1,2),(2,3),(3,4)),
                ((0,1),(0,2),(0,3),(3,4))):
        for tree in permutations(raw):
            other = []
            for v in B:
                odd = set()
                for i, edge in enumerate(tree):
                    if v & (1 << i):
                        odd.symmetric_difference_update(edge)
                if len(odd) != 2:
                    break
                other.append(sorted(odd))
            if len(other) == 4:
                return dict(Y=tree, B=other)
    return None


def run():
    axes = (1, 2, 4, 8)
    checked = Counter()
    hits = {}
    binary = None
    for B in combinations(range(1, 16), 4):
        if rank(B) != 4 or tight_masks(B, 4):
            continue
        F = edges_of(B, 4)
        size = len(F)
        if size == 0:
            continue
        # Canonicalize the known basis under coordinate permutations.
        def mapvec(v, perm):
            return sum(1 << perm[i] for i in range(4) if v & (1 << i))
        if any(tuple(sorted(mapvec(v, p) for v in B)) < B for p in permutations(range(4))):
            continue
        k = str(size)
        checked[f"orbits_F{k}"] += 1
        for D in double_graphs(4):
            om = tuple((1 << i)|(1 << j) for i, j in D)
            q = sum(x in F for x in D)
            if not q:
                continue
            for maj in all_majors(om, axes):
                targets = {}
                starts = []
                for p in permutations(B):
                    for s in permutations(B):
                        rows = (p, s)+maj
                        loss, d = deficit(rows)
                        if loss == 0:
                            for j in range(4):
                                targets.setdefault((j, p[j], s[j]), (p,s))
                        elif loss == 1 and any(not (r[d]&om[d]) for r in (p,s)):
                            starts.append((rows,d))
                for rows, d in starts:
                    col = [r[d] for r in rows]
                    T = next((t for (j, a, b), t in targets.items() if j == d and
                              rank([a,col[1]]+col[2:]) < 4 and rank([col[0],b]+col[2:]) < 4), None)
                    if T is None:
                        continue
                    checked[f"stalls_F{k}"] += 1
                    exits = []
                    for h in D[d]:
                        z = 1 << h
                        if rank(col+[z]) != 4:
                            continue
                        for r in (2,3):
                            if rank(col[:r]+col[r+1:]) != 3:
                                continue
                            w = rows[r][d]
                            j = rows[r].index(z)
                            step = (r,d,j)
                            t = swap(rows, *step)
                            path = [step]
                            if deficit(t)[0] and t[2][j] == t[3][j]:
                                for edge in push(t,j,w,z,protect=d):
                                    t = swap(t,*edge)
                                    path.append(edge)
                                    assert deficit(t)[0] <= 1
                                    if not deficit(t)[0]:
                                        break
                            end = deficit(t)[0]
                            newq = None
                            if end:
                                assert all(s.bit_count()==2 for s in omission(t))
                                newq = sum(any(not (x&p) for x in B) for p in omission(t))
                            exits.append((path,end,newq))
                    assert exits
                    if any(loss == 0 or newq < q for _,loss,newq in exits):
                        continue
                    checked[f"failed_openings_F{k}"] += 1
                    graph = graphic_tree(B)
                    if binary is None:
                        from collections import deque
                        queue = deque([(rows, [])])
                        seen = {rows}
                        while queue and binary is None:
                            cur, path = queue.popleft()
                            for rr in range(4):
                                for aa, bb in combinations(range(4), 2):
                                    step = (rr, aa, bb)
                                    nxt = swap(cur, *step)
                                    if nxt in seen:
                                        continue
                                    loss = deficit(nxt)[0]
                                    if not loss and binary is None:
                                        binary = dict(B=B, F=F, rows=rows, target=T, q=q,
                                                      openings=exits, shortest_repair=path+[step])
                                    if loss == 1:
                                        seen.add(nxt)
                                        queue.append((nxt, path+[step]))
                    if graph and k not in hits:
                        hits[k] = dict(B=B, F=F, graph=graph, rows=rows, target=T, q=q, openings=exits)
    return dict(census=checked, binary_witness=binary, first_graphic_by_edge_count=hits)


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
