"""Independent orbit counts by the double-coset formula for the monomial group."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import factorial, prod
import json


def partitions(n, least=1):
    if n == 0:
        yield ()
    for i in range(least, n+1):
        for tail in partitions(n-i, i):
            yield (i,)+tail


def plus(x, y, q):
    return x ^ y if q == 4 else (x+y) % q


def minus(x, q):
    return x if q == 4 else (-x) % q


def multiply(x, y, q):
    if q != 4:
        return x*y % q
    # Standard polynomial basis for F2[t]/(t^2+t+1).
    v = (x if y & 1 else 0) ^ ((x << 1) if y & 2 else 0)
    return v ^ 7 if v & 4 else v


def divide_monic(f, g, q):
    work = list(f)
    quot = [0]*(len(f)-len(g)+1)
    for j in reversed(range(len(quot))):
        c = work[j+len(g)-1]
        quot[j] = c
        for k, v in enumerate(g):
            work[j+k] = plus(work[j+k], minus(multiply(c, v, q), q), q)
    return tuple(quot), tuple(work[:len(g)-1])


@lru_cache(None)
def irreducible_factors(f, q):
    for degree in range(1, (len(f)-1)//2 + 1):
        for coeffs in product(range(q), repeat=degree):
            if not coeffs[0]:
                continue
            g = coeffs+(1,)
            h, rem = divide_monic(f, g, q)
            if not any(rem):
                return irreducible_factors(g, q)+irreducible_factors(h, q)
    return (f,)


def centralizer(primary, q):
    answer = Fraction(1)
    for f, blocks in primary:
        d = len(f)-1
        exponent = d*sum(sum(e >= j for e in blocks)**2 for j in range(1, max(blocks)+1))
        answer *= q**exponent
        for multiplicity in Counter(blocks).values():
            for j in range(1, multiplicity+1):
                answer *= 1-Fraction(1,q**(d*j))
    assert answer.denominator == 1
    return int(answer)


def count(n, q):
    classes = Counter()
    for cycle_lengths in partitions(n):
        cycles = Counter(cycle_lengths)
        num_perms = factorial(n)//prod(size**mult*factorial(mult) for size,mult in cycles.items())
        lift_count = num_perms * (q-1)**(n-len(cycle_lengths))
        for cycle_products in product(range(1,q), repeat=len(cycle_lengths)):
            elementary = defaultdict(list)
            for k,c in zip(cycle_lengths,cycle_products):
                poly = (minus(c,q),)+(0,)*(k-1)+(1,)
                for f,e in Counter(irreducible_factors(poly,q)).items():
                    elementary[f].append(e)
            primary = tuple(sorted((f,tuple(sorted(parts))) for f,parts in elementary.items()))
            classes[primary] += lift_count
    order = factorial(n)*(q-1)**n
    assert sum(classes.values()) == order
    numerator = sum(size**2*centralizer(t,q) for t,size in classes.items())
    result, remainder = divmod(numerator,order**2)
    assert remainder == 0
    return dict(monomial_order_in_GL=order, similarity_types=len(classes), double_cosets=result)


if __name__ == "__main__":
    expected = {(7,2):6843555, (5,3):69956, (5,4):2768643, (5,5):60315159}
    output = {}
    for (n,q), orbits in expected.items():
        value = count(n,q)
        assert value["double_cosets"] == orbits
        output[f"rank{n}_field{q}"] = value
    print(json.dumps(output,indent=2))
