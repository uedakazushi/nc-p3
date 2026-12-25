"""Primitive Legendre points modulo sign, with three cusp permutations."""
from collections import Counter
from math import gcd

from sympy import divisors, factorint, totient

LOOPS = ((1, 2, 0, 1), (1, 0, -2, 1), (1, -2, 2, -3))


def invariants(n):
    """Return (components, degree, number of cusps, genus) per period."""
    if n < 3:
        raise ValueError("minimal period must be at least three")
    k = 3 if n % 2 == 0 else 1
    j = n*n
    for p in factorint(n):
        j = j//p**2 * (p**2-1)
    c = sum(int(totient(d)*totient(n//d))*gcd(2, n//d)
            for d in divisors(n))//2
    assert j % (2*k) == 0 and (j-6*c) % (4*k) == 0
    return k, j//(2*k), 3*c//k, 1+(j-6*c)//(4*k)


def normalized(n, a, b):
    return min((a % n, b % n), (-a % n, -b % n))


def action(n, matrix, point):
    a, b = point
    x, y, z, w = matrix
    return normalized(n, a*x+b*y, a*z+b*w)


def orbits(n, points, matrices):
    todo = set(points)
    while todo:
        v = todo.pop()
        orbit = {v}
        stack = [v]
        while stack:
            v = stack.pop()
            for m in matrices:
                w = action(n, m, v)
                if w in todo:
                    todo.remove(w)
                    orbit.add(w)
                    stack.append(w)
                else:
                    assert w in orbit
        yield orbit


def components(n):
    points = {normalized(n, a, b) for a in range(n) for b in range(n)
              if gcd(a, b, n) == 1}
    for sheet in orbits(n, points, LOOPS[:2]):
        cycles = [Counter(map(len, orbits(n, sheet, (m,)))) for m in LOOPS]
        yield sheet, cycles


if __name__ == "__main__":
    print("period, components, degree, cusps, genus")
    for period in range(3, 17):
        print(period, *invariants(period))
