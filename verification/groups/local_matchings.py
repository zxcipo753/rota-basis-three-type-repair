"""Signed local matching expansion for integer coefficient certificates."""


class Limit(Exception):
    pass


def bits(x):
    while x:
        t = x & -x
        yield t.bit_length() - 1
        x -= t


def factors(rec):
    a, b, c = rec["typ"]
    out = []
    for J in rec["rows"]:
        choices = [J & col for col in rec["columns"]]
        tab = {}
        count = [0]

        def match(todo, avail, old, red, sg):
            count[0] += 1
            if count[0] > 10000:
                raise Limit
            if not todo:
                tab[red] = tab.get(red, 0) + sg
                return
            g = min(todo, key=lambda k: (choices[k] & avail).bit_count())
            tail = tuple(k for k in todo if k != g)
            p = todo.index(g)
            for j in bits(choices[g] & avail):
                bit = 1 << j
                parity = p + (avail & (bit - 1)).bit_count()
                match(
                    tail,
                    avail ^ bit,
                    old,
                    red | (bit if g < b else 0),
                    -sg if parity % 2 else sg,
                )

        match(tuple(range(b + c)), J, 0, 0, 1)
        out.append({k: v for k, v in tab.items() if v})
    return out
