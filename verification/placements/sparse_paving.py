"""Two checks of every node in the rank-five Hall relabelling tree."""
from itertools import combinations
import json

V = tuple(range(5))
EDGES = tuple(combinations(V, 2))
RED = tuple(tuple(sorted((i, (i+1)%5))) for i in V)
BLUE = tuple(tuple(sorted((i, (i+2)%5))) for i in V)
SAME = '01234'
# Pattern numbers start at zero; the two strings label the two directed cycles.
TREE = {
    0: ((SAME,'21034'), {5:(SAME,'13420'), 25:(SAME,'03412')}),
    10: (('01342','12340'), {}),
    11: ((SAME,'01432'), {}),
    25: ((SAME,'10432'), {6:(SAME,'12430'), 31:(SAME,'10234')}),
}


def stars_and_patterns(order, rename):
    a,b = order
    assert sorted(a) == sorted(b) == list(SAME)
    labels = [rename[int(c)] for c in a] + [rename[5+int(c)] for c in b]
    label = dict(zip(RED+BLUE, (1 << j for j in labels)))
    stars = [sum(label[e] for e in EDGES if i in e) for i in V]
    pats = []
    for triangle in combinations(V,3):
        pats.append(frozenset(stars[i] | label[tuple(j for j in triangle if j!=i)]
                              for i in triangle))
    for e,f in combinations(EDGES,2):
        if set(e).isdisjoint(f):
            pats.append(frozenset([*(stars[i] | label[f] for i in e),
                                   *(stars[i] | label[e] for i in f)]))
    for e in EDGES:
        pats.append(frozenset(stars[i] | label[e] for i in V if i not in e))
    assert len(set(pats)) == 35
    return stars,pats


def admissible(required):
    return all((a & b).bit_count() != 4 for a,b in combinations(required,2))


def by_intersection(stars, prior):
    """Independently force a witness of size 6-k into k closures."""
    forced = set()
    for k in (3,4,5):
        for vertices in combinations(V,k):
            for edges in combinations(range(10),6-k):
                target = sum(1 << j for j in edges)
                closures = [stars[i] | target for i in vertices]
                if any(h.bit_count()>5 for h in closures):
                    continue
                new = frozenset(h for h in closures if h.bit_count()==5)
                if admissible(prior | new):
                    forced.add(new)
    return forced


def alternatives(order, rename, prior):
    stars, pats = stars_and_patterns(order,rename)
    candidates = {i:p for i,p in enumerate(pats) if admissible(prior | p)}
    assert by_intersection(stars,prior) == set(candidates.values())
    return candidates


def check():
    identity = tuple(range(10))
    root = alternatives((SAME,SAME),identity,frozenset())
    assert len(root)==35
    seen = set()
    orbits = []
    levels = [1,0,0]
    for index,(next_order, leaves) in TREE.items():
        orbit = set()
        for u in (1,2,3,4):
            for v in V:
                rename = tuple((RED+BLUE).index(tuple(sorted(((u*i+v)%5,(u*j+v)%5))))
                               for i,j in RED+BLUE)
                prior = stars_and_patterns((SAME,SAME),rename)[1][index]
                if prior in orbit:
                    continue
                assert prior not in seen
                orbit.add(prior)
                children = alternatives(next_order,rename,prior)
                assert children.keys() == leaves.keys()
                levels[1] += 1
                for child,pattern in children.items():
                    assert alternatives(leaves[child],rename,prior | pattern) == {}
                    levels[2] += 1
        seen.update(orbit)
        orbits.append(len(orbit))
    assert seen == set(root.values()) and orbits == [10,10,5,10]
    assert levels == [1,35,40]
    stars,_ = stars_and_patterns((SAME,SAME),identity)
    outside = 1 << 10
    swaps = 0
    for cycle in (RED,BLUE):
        for e,f in combinations(cycle,2):
            if set(e).isdisjoint(f):
                continue
            a,b = (RED+BLUE).index(e),(RED+BLUE).index(f)
            perm = list(identity)
            perm[a],perm[b] = perm[b],perm[a]
            changed,_ = stars_and_patterns((SAME,SAME),perm)
            fixed = [s for s,t in zip(stars,changed) if s==t]
            assert len(fixed)==3 and fixed[0] & fixed[1] & fixed[2] == 0
            assert all(((s | outside) & (t | outside)).bit_count()==4
                       for s,t in zip(stars,changed) if s!=t)
            swaps += 1
    assert swaps==10
    return dict(patterns=[10,15,10],orbits=orbits,tree_levels=levels,
                nodes=sum(levels),outside_swaps=swaps)


if __name__=='__main__':
    print(json.dumps(check()))
