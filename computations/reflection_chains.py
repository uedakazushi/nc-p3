"""Discriminant groups of normal quartic symmetroids and their splittings.

The code uses the root lattices, independently of the prime-order averaging
argument in the paper. It checks all isotropic subgroups subject to the
polarization and minimum norm tests, including noncyclic candidates.
"""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import gcd, prod


@cache
def partitions(total, bound=10):
    if total == 0:
        return ((),)
    return tuple((m,)+p for m in range(min(total, bound), 0, -1)
                 for p in partitions(total-m, m))


def moduli(parts):
    return (4, *(2*m for m in parts))


def add(x, y, mod):
    return tuple((a+b) % n for a, b, n in zip(x, y, mod, strict=True))


def scale(x, k, mod):
    return tuple((a*k) % n for a, n in zip(x, mod, strict=True))


def norm(x, mod):
    return sum((F(a*(n-a), n) for a, n in zip(x[1:], mod[1:], strict=True)), F(0))


def q(x, mod):
    return (F(x[0]**2, 4) - norm(x, mod)) % 2


def pair(x, y, mod):
    return sum((F(a*b, n) for a, b, n in zip(x, y, mod, strict=True)), F(0)) % 1


def extension(h, g, mod):
    # Expand H + <g>, stopping at the first multiple in H.
    out = set(h)
    x = g
    while x not in h:
        out.update(add(v, x, mod) for v in h)
        x = add(x, g, mod)
    return frozenset(out)


@cache
def subgroups(parts):
    """Subgroups, before reversing or permuting chains."""
    mod = moduli(parts)
    zero = (0,)*len(mod)
    gamma = (2, *parts)
    if q(gamma, mod):
        raise ValueError("the half class must be isotropic")
    base = frozenset((zero, gamma))
    allowed = set()
    for x in product(*(range(n) for n in mod)):
        if pair(x, gamma, mod) or q(x, mod):
            continue
        minimum = norm(x, mod)
        if x != zero and x[0] == 0 and minimum <= 2:
            continue
        if x[0] == 2 and minimum <= 1:
            continue
        allowed.add(x)
    # Every element of H has all its multiples and gamma-translates in H.
    possible = [g for g in allowed if extension(base, g, mod) <= allowed]
    seen = {base}
    queue = [base]
    while queue:
        h = queue.pop()
        for g in possible:
            if g not in h:
                k = extension(h, g, mod)
                if k not in seen and k <= allowed:
                    seen.add(k)
                    queue.append(k)
    return tuple(sorted(seen, key=lambda h: (len(h), sorted(h))))


def torsion_record(parts, h):
    """Represent the projected subgroup by rows up to signs and equal parts."""
    rows = [x[1:] for x in h if x[0] == 0]
    if len(rows) == 1:
        return 1, (0,)*len(parts)
    mod = moduli(parts)
    cyclic = [r for r in rows if len({scale((0, *r), k, mod)
                                     for k in range(len(rows))}) == len(rows)]
    if not cyclic:
        raise ValueError("noncyclic exceptional torsion")
    # Equal parts can be permuted. Each chain can be reversed separately.
    def key(r):
        pairs = sorted((-m, min(x, 2*m-x)) for m, x in zip(parts, r, strict=True))
        return tuple(x for _, x in pairs)
    return len(rows), min(map(key, cyclic))


def configurations():
    return sorted({(p, *torsion_record(p, h))
                   for p in partitions(10) for h in subgroups(p)})


def cover(parts, k, x):
    """Return the chain lengths on the cover, topological Euler number, degree."""
    if k == 1:
        raise ValueError("a nontrivial cyclic cover is required")
    indices = []
    for m, i in zip(parts, x, strict=True):
        inertia = 2*m // gcd(2*m, i)
        if k % inertia:
            raise ValueError("local inertia must divide the degree")
        indices += [2*m//inertia]*(k//inertia)
    return sorted(n-1 for n in indices if n > 1), 4*k+sum(indices), 4*k


def nearby(parts, k, x):
    """Keep the torsion elements whose weights are integral at all cuts."""
    out = set()
    for groups in product(*(partitions(m) for m in parts)):
        kept = 0
        for mult in range(k):
            if all((2*a*mult*i) % (2*m) == 0
                   for m, i, group in zip(parts, x, groups, strict=True) for a in group):
                kept += 1
        out.add((tuple(sorted(sum(groups, ()), reverse=True)), kept))
    return out


def check_gluing(parts, order, generators, orders, target):
    """Check all elements in the graph over H^perp/H, with target norms."""
    mod = moduli(parts)
    h = next(h for h in subgroups(parts) if len(h) == 2*order)
    assert all(pair(g, x, mod) == 0 for g in generators for x in h)
    assert all(scale(g, k, mod) in h for g, k in zip(generators, orders, strict=True))
    seen = set()
    for a in product(*(range(k) for k in orders)):
        v = (0,)*len(mod)
        for g, e in zip(generators, a, strict=True):
            v = add(v, scale(g, e, mod), mod)
        coset = min(add(v, x, mod) for x in h)
        assert coset not in seen and (q(v, mod) + target(*a)) % 2 == 0
        seen.add(coset)
    assert len(seen) == prod(orders) and len(h)**2 * len(seen) == prod(mod)
    return len(seen)


def primitive_seeds():
    # In the first target the representatives are u/2, v/2, 4v^*.
    return [
        check_gluing((10,), 1, [(2, 0), (1, 5), (0, 4)], (2, 2, 5),
                     lambda a, b, c: a*a+F(3*b*b, 2)+a*b+4*b*c+F(16*c*c, 5)),
        check_gluing((9, 1), 3, [(1, 0, 1)], (4,), lambda a: F(a*a, 4)),
        check_gluing((5, 5), 5, [(1, 5, 0)], (4,), lambda a: F(a*a, 4)),
    ]


if __name__ == "__main__":
    configs = configurations()
    print("Partitions", len(partitions(10)), "types", len(configs))
    print("Glued discriminant sizes", primitive_seeds())
    table = Counter()
    adjacency = {}
    for p, k, x in configs:
        if k > 1:
            print("Cyclic", p, k, x, "cover", *cover(p, k, x))
        table[len(p)-1, gcd(*p)] += 1
        adjacency[p, k] = nearby(p, k, x)
    assert all(b in adjacency and adjacency[b] <= reach
               for reach in adjacency.values() for b in reach)
    print("Dimension, numerical generator, count")
    for (dim, d), count in sorted(table.items()):
        print(dim, d, count)
    print("Strict comparable pairs", sum(len(v)-1 for v in adjacency.values()))
