"""Parity on the Kummer nodes and the lattice of the minimal two-point surface."""
from itertools import product
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from quantum_diagonal import intersection

PAIR = tuple((i, j) for i, j in product(range(1, 4), repeat=2) if i != j)
GRAM = sp.Matrix([[0, 0, -1], [0, 2, 0], [-1, 0, 0]])
BASIS = sp.diag(2, 1, 2)


def polar(s, v, w):
    def f(z):
        return int((z >> 2, z & 3) in s)
    return (f(v ^ w)+f(v)+f(w)+f(0)) % 2


def test_form(x, mid, y, v, w):
    def b(u, h):
        a, c = u >> 1, u & 1
        d, e = h >> 1, h & 1
        return x*a*d+mid*(a*e+c*d)+y*c*e
    return (b(v >> 2, w & 3)+b(w >> 2, v & 3)) % 2


def cosets():
    answers = []
    for selection in product((0, 1), repeat=6):
        s = {p for p, k in zip(PAIR, selection) if k}
        for t in product((0, 1), repeat=3):
            if all(polar(s, v, w) == test_form(*t, v, w)
                   for v, w in product(range(16), repeat=2)):
                answers.append((len(s), t))
    return answers


def index():
    d = (BASIS.T*GRAM*BASIS).det()
    e = intersection()[1:, 1:].det(method='domain-ge')
    return abs(d), sp.sqrt(abs(e/d))


if __name__ == '__main__':
    print('allowed subsets and (x,z,y) mod 2:', cosets())
    print('discriminant and boundary index:', index())
