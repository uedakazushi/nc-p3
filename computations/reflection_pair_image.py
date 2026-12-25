"""The plane Kummer map, and cyclic subgroups on the square elliptic curve."""
from itertools import product
from math import gcd

import sympy as sp


def kummer(a, b, c, u, v):
    return b*b-4*a*c, 2*b*(c+a*u)-4*a*a*v, (c-a*u)**2+4*a*b*v


def addition_check():
    x, y, u, v = sp.symbols("x y u v")
    a, b, c = kummer(1, -x-y, x*y, u, v)
    f, h = x**3+u*x+v, y**3+u*y+v
    m = f+h-(x+y)*a
    assert sp.expand(2*m+b) == 0
    assert sp.expand(m*m-4*f*h-a*c) == 0
    assert sp.expand(kummer(1, -2*x, x*x, u, v)[2].subs(v, -x**3-u*x)
                     - (3*x*x+u)**2) == 0
    return True


def quarters(n):
    """For each cyclic N of order n, count lifts by the two Gaussian factors."""
    m = 2*n
    visited = set()
    for a, b in product(range(n), repeat=2):
        if gcd(a, b, n) != 1 or (2*a, 2*b) in visited:
            continue
        kernel = {(2*j*a % m, 2*j*b % m) for j in range(n)}
        visited.update(kernel)
        rotated = {(-y % m, x) for x, y in kernel}
        size = len(rotated & kernel)
        multiplicity = sum(((x-y) % m, (x+y) % m) in kernel and
                           ((x+y) % m, (y-x) % m) in kernel
                           for x, y in product(range(m), repeat=2))
        yield size, multiplicity


if __name__ == "__main__":
    print("addition", addition_check())
    for n in (2, 3, 4, 5, 10, 13, 15, 25):
        print(n, sorted(set(quarters(n))))
