"""E7 subsystems and Hurwitz bounds for a moving octad.

These checks use necessary conditions. No branch profile is assumed
realizable, and no search for equivalences at isolated fibers is used.
"""

from collections import Counter, deque
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import comb, factorial, lcm


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def reflect(x, u):
    # All roots are doubled, with squared norm eight.
    t, remainder = divmod(dot(x, u), 4)
    assert not remainder
    return tuple(a-t*b for a, b in zip(x, u, strict=True))


def roots():
    diff = frozenset(tuple(2*((k == i)-(k == j)) for k in range(8))
                     for i in range(8) for j in range(8) if i != j)
    other = frozenset(tuple(1 if k in j else -1 for k in range(8))
                      for j in combinations(range(8), 4))
    return diff, other


def subsystems():
    """Orbit of coordinate differences and their common roots."""
    initial, other = roots()
    known = {initial}
    queue = deque(known)
    generators = [tuple(2*((k == i)-(k == i+1)) for k in range(8))
                  for i in range(7)]+[max(other)]
    while queue:
        model = queue.popleft()
        for u in generators:
            new = frozenset(reflect(x, u) for x in model)
            if new not in known:
                known.add(new)
                queue.append(new)
    return known


def partitions(n, least=1):
    if not n:
        yield ()
    for k in range(least, n+1):
        for rest in partitions(n-k, k):
            yield (k,)+rest


TYPES = [parts for parts in partitions(8) if len(parts) < 8]


def profiles(left=16, start=0):
    """All cycle-type multisets of the indicated total ramification."""
    if not left:
        yield ()
        return
    for i in range(start, len(TYPES)):
        kind = TYPES[i]
        weight = 8-len(kind)
        if weight <= left:
            for rest in profiles(left-weight, i):
                yield (kind,)+rest


def area(orders):
    return sum((F(e-1, e) for e in orders), F(-2))


def fixed(orders, types, alternating):
    """Fixed points of a transposition or, for A8, a double transposition."""
    target = 2 if alternating else 1
    centralizer = factorial(8)//(2*210 if alternating else 28)
    total = 0
    for e, p in zip(orders, types, strict=True):
        if e % 2:
            continue
        # The unique involution acts by a half turn on these cycles.
        swaps = sum(c//2 for c in p if (e//2) % c != 0)
        if swaps == target:
            total += F(centralizer, e)
    return total


def signatures():
    # i <= 3, j <= 4, k <= 12 follow from the reciprocal sum.
    return {sig: area(sig) for sig in combinations_with_replacement(range(2, 13), 3)
            if 0 < area(sig) <= F(1, 12)}


def possibilities(alt, sig):
    """Fixed point counts on Z compatible with the larger group."""
    amounts = {0}
    for e in sig:
        if e % 2:
            continue
        if not alt and e % 4 == 0:
            continue
        centralizer = 1536 if alt else 46080
        amounts |= {s+F(centralizer, e) for s in amounts}
    # For A8 the nonzero amounts are lower bounds.
    return amounts


def node_degree(a, b):
    """Normalized degree of the product of four coordinates on an ordered cover."""
    if a < 1 or b < 1 or a+b > 8:
        raise ValueError("Expected positive disjoint multiplicities")
    return sum(comb(a, i)*comb(b, j)*comb(8-a-b, 4-i-j)*max(F(0), F(i, a)-F(j, b))
               for i in range(5) for j in range(5-i)) / F(70)


def check_hurwitz(genus=1):
    sigs = signatures()
    steps = Counter()
    if genus not in (0, 1):
        raise ValueError("Expected genus zero or one")
    for p in profiles(14+2*genus):
        alt = all(len(c) % 2 == 0 for c in p)
        orders = tuple(lcm(*c) for c in p)
        a = area(orders)
        steps["A8" if alt else "S8"] += 1
        for sig, b in sigs.items():
            # For A8 in full W the index doubles.
            if alt:
                assert a < 144*b
            elif sum(m % 2 == 0 for m in sig) < 2:
                continue
            if a < 72*b:
                continue
            for n in range(1, int(a/(72*b))+1):
                if n == 1 and a != 72*b:
                    continue
                steps["genera"] += 1
                if n == 1 and not all(any(m % e == 0 for m in sig) for e in orders):
                    continue
                steps["inertia"] += 1
                f = fixed(orders, p, alt)
                possible = possibilities(alt, sig)
                # The S8 transpositions have disjoint fixed loci.
                if not alt:
                    bound = (72*b+2)*factorial(8)/28
                    possible = {v for v in possible if v <= bound}
                if n == 1:
                    if alt and f and not any(0 < v <= f for v in possible):
                        continue
                    if not alt and f not in possible:
                        continue
                else:
                    if f and not any(possible):
                        continue
                raise AssertionError((p, sig, a, n, f))
    return steps


if __name__ == "__main__":
    diff, other = roots()
    orbit = subsystems()
    print("Intersection with A7:", sorted(Counter(len(k & diff) for k in orbit).items()))
    print("Orthogonal unoriented pairs:", sum(dot(x, y) == 0 for x, y in
          combinations([u for u in diff | other if u > tuple(-v for v in u)], 2)))
    print("Branch signatures:", sorted(signatures()))
    for g in (1, 0):
        print("Hurwitz checks:", g, dict(check_hurwitz(g)))
    print("Nodal minima:", *(min(node_degree(a, b) for b in range(a, 9-a))
                             for a in range(1, 5)))
