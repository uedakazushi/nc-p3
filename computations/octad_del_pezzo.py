"""Lattice, lift and monodromy checks for the plane quartic description."""
from fractions import Fraction
from itertools import combinations
from math import gcd

import sympy as sp


def lattice():
    """Use twice the roots as coordinates in the hyperplane of Q^8."""
    eye = sp.eye(8)
    e = [eye[:, i] for i in range(8)]
    a7 = [2*(e[i]-e[j]) for i, j in combinations(range(8), 2)]
    halves = [2*sum((e[j] for j in (0, *triple)), sp.zeros(8, 1))-sp.ones(8, 1)
              for triple in combinations(range(1, 8), 3)]
    roots = a7 + halves
    d = sp.Matrix.hstack(*(e[i]-e[i+1] for i in range(6)), sp.zeros(8, 1))
    # Specify the last generator independently of the list ordering.
    d[:, 6] = sp.ones(8, 1)/2 - e[0]-e[1]-e[2]-e[7]
    h = sp.Matrix.hstack(*(e[i]-e[i+1] for i in range(1, 7)), e[0]-e[1]-e[2]-e[3])
    form = sp.diag(-1, *([1]*7))
    assert d.T*d == h.T*form*h and (d.T*d).det() == 2
    assert h.T*form*(3*e[0]-sum(e[1:], sp.zeros(8, 1))) == sp.zeros(7, 1)
    change = h*(d.T*d).inv()*d.T
    images = change*sp.Matrix.hstack(*roots)/2
    assert all(a.is_Integer for a in images)
    assert sorted(abs(t) for t in images[0, :]) == [0]*21 + [1]*35 + [2]*7
    return len(roots), (h.T*form*h).det()


def sizes(n, maximum):
    if n == 0:
        yield ()
    for first in range(min(n, maximum), 0, -1):
        for tail in sizes(n-first, first):
            yield (first, *tail)


def defects(m, partition):
    """Attainable initial defects before enforcing the delta period."""
    allowed = {0}
    for size in partition:
        sums = {sum(values) % m for values in combinations(range(m), size)}
        allowed = {(x+y) % m for x in allowed for y in sums}
    return {(1-n+2*s) % m for s in range(m) for n in allowed}


def lift_check(m):
    possible = 0
    exceptional = []
    for partition in sizes(8, 8):
        values = defects(m, partition)
        if max(partition) > m:
            assert not values
        elif min(partition) == m:
            assert m in (2, 4, 8) and values == set(range(1, m, 2))
            exceptional.append(partition)
        else:
            assert values == set(range(m))
            possible += 1
    return possible, exceptional


def mark_count(m):
    numerator = Fraction(m*m, 1 if m == 2 else 2)
    for prime in sp.factorint(m):
        numerator *= Fraction(prime*prime-1, prime*prime)
    assert numerator.denominator == 1
    return numerator.numerator


def transvections(m):
    """Follow both elementary monodromies on signed primitive vectors."""
    def signed(a, b):
        return min((a % m, b % m), (-a % m, -b % m))

    start = signed(1, 0)
    orbit = {start}
    queue = [start]
    while queue:
        a, b = queue.pop()
        for v in (signed(a+b, b), signed(a, b-a)):
            if v not in orbit:
                orbit.add(v)
                queue.append(v)
    expected = {signed(a, b) for a in range(m) for b in range(m) if gcd(a, b, m) == 1}
    assert expected == orbit and len(orbit) == mark_count(m)
    return len(orbit)


if __name__ == "__main__":
    print("Root pairs and determinant:", lattice())
    for m in range(2, 13):
        print(m, lift_check(m), transvections(m))
