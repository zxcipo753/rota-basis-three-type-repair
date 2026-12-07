"""Direct verification in exterior coordinates over F_2. No orbit-rank search is used."""
from hashlib import sha256
from itertools import permutations
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
FULL = 127


def group_action(word, permutation):
    def translate(edge):
        return sum(1 << permutation[j] for j in range(7) if edge & (1 << j))
    z = tuple(translate(edge) for edge in word)
    return tuple(sorted(z[:6])) + (z[6],)


def basis_word(word):
    return (len(word) == 7 and tuple(sorted(set(word[:6]))) == word[:6]
            and all(0 < a < FULL and a.bit_count() == 3 for a in word)
            and all(sum(a >> j & 1 for a in word) == 3 for j in range(7)))


def toggle(s, v):
    if v in s:
        s.remove(v)
    else:
        s.add(v)


def read_certificate():
    data = json.loads((HERE/'prefix.json').read_text())
    a = [tuple(x) for x in data['sources']]
    b = [tuple(x) for x in data['targets']]
    assert len(a) == len(set(a)) and len(b) == len(set(b))
    assert all(basis_word(x) for x in a+b)
    H = [tuple((k*j+t) % 7 for j in range(7))
         for k in (1,2,4) for t in range(7)]
    sources = set()
    for x in a:
        orbit = {group_action(x,p) for p in H}
        assert not sources.intersection(orbit)
        sources.update(orbit)
    targets = set()
    for x in b:
        orbit = {group_action(x,p) for p in permutations(range(7))}
        assert not targets.intersection(orbit)
        targets.update(orbit)
    return sources,targets


def add_beta(sources):
    """Enumerate allowed column images before sorting the first six coordinates."""
    result = set()
    for x in sources:
        options = [[(1 << j, FULL ^ (a | (1 << j)))
                    for j in range(7) if not (a >> j & 1)] for a in x]
        def visit(i, used, first, occupied):
            if i == 6:
                # The distinguished exterior factor has its own separate slot.
                missing = FULL ^ used
                if x[6] & missing == 0:
                    last = FULL ^ (x[6] | missing)
                    toggle(result,tuple(sorted(first))+(last,))
                return
            for bit,y in options[i]:
                if bit & used or y in occupied:
                    continue
                occupied.add(y)
                first.append(y)
                visit(i+1,used|bit,first,occupied)
                first.pop()
                occupied.remove(y)
        visit(0,0,[],set())
    return result


def transvection(targets):
    """Use actual four-subsets and expand e_0 -> e_0 + t e_1 over F_2[t]."""
    coefficients = [set() for _ in range(5)]
    raw = [0]*5
    for word in targets:
        v = [FULL ^ t for t in word]
        change = [i for i,edge in enumerate(v) if edge & 1 and not edge & 2]
        for s in range(1,1 << len(change)):
            u = list(v)
            for j,slot in enumerate(change):
                if s >> j & 1:
                    u[slot] ^= 3
            if len(set(u[:6])) < 6:
                continue
            degree = s.bit_count()
            raw[degree] += 1
            toggle(coefficients[degree], tuple(sorted(u[:6]))+(u[6],))
    assert all(not coeff for coeff in coefficients)
    assert raw[1] and raw[2] and raw[3]
    return raw[1:4]


def check():
    x,y = read_certificate()
    assert x and y and add_beta(x) == y
    raw = transvection(y)
    catalogue = lambda s: sha256(b''.join(bytes(w) for w in sorted(s))).hexdigest()
    return dict(labelled_source_terms=len(x),labelled_target_terms=len(y),
                source_sha256=catalogue(x),target_sha256=catalogue(y),
                transvection_terms=raw,positive_degree_coefficients=[0,0,0])


if __name__ == '__main__':
    print(json.dumps(check(),sort_keys=True))
