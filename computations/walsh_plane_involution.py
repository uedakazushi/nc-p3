"""The finite quadratic space of a plane-fixing involution on a smooth quartic."""

from collections import Counter
from itertools import product

import sympy as sp


def pair(x, y):
    return (x & y).bit_count() % 2


def base_q(x, y, z):
    # V, a dual space to V, and the six-dimensional orthogonal factor.
    # In a blow-up basis the characteristic element has eight odd coordinates.
    return pair(x, y) ^ pair(x, 255) ^ pair(z, z >> 3 & 7)


def reduced(t, z):
    return pair(z, z >> 3 & 7) ^ pair(t, z >> 3 & 7) ^ pair(t >> 3 & 7, z)


def zeros(t):
    return sum(1-reduced(t, z) for z in range(64))


def odd():
    return [t for t in range(64) if zeros(t) == 28]


def lift_count(t):
    # Only t in the six-dimensional factor and the eight characteristic
    # coordinates of the dual space affect the change of the square mod 8.
    return Counter(pair(x, 255) ^ pair(t, z >> 3 & 7) ^ pair(t >> 3 & 7, z)
                   for x in range(256) for z in range(64))


def sizes():
    D = Counter((base_q(x, 255, t), t) for x in range(256) for t in range(64))
    return {t: D[1, t]*lift_count(t)[1]//2 for t in odd()}


def equations():
    w, q, f = sp.symbols('w q f')
    z = w**2+q
    eq = w**4+2*q*w**2+f
    return sp.expand(z**2-(q**2-f)-eq), sp.diff(eq, w)-4*w*z


def symplectic(p):
    n = sp.Rational(24, p+1)
    return n, 24-n, (24-n)*(p-1)/p


if __name__ == "__main__":
    counts = sizes()
    print("quadratic forms:", len(counts))
    print("lifts per form:", sorted(set(counts.values())))
    print("identified:", sum(counts.values()))
    print("up to isomorphism:", sum(counts.values())//2)
