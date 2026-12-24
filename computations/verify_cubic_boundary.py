"""Checks for the two mark changes and for the c4 normalization."""
from collections import Counter
from itertools import permutations, product

import sympy as sp

from cubic_pencil_category import x, y, z, t, _derivatives


def verify_marks():
    u, a, b = x, y, z
    A, B, D = sp.symbols('A B D')
    for q in (1, -1, sp.I, -sp.I):
        g = 3*(1-q)*u*a*b-A*u**3-3*B*u**2*t/2-3*D*u*t**2
        e = -(1+sp.sympify(q))/2
        derivatives = _derivatives(g, e)
        first = sp.Matrix([[-A, 0, 0, -B/2], [0, 0, -q, 0],
                           [0, 1, 0, 0], [-B/2, 0, 0, -D]])
        assert derivatives[:, 0] == first.reshape(16, 1)
        second, third = sp.zeros(4), sp.zeros(4)
        second[0, 2], second[2, 0] = 1, -q
        third[1, 0], third[0, 1] = 1, -q
        assert derivatives[:, 1] == second.reshape(16, 1)
        assert derivatives[:, 2] == third.reshape(16, 1)
        h = g.subs({a: 0, b: 0})
        assert (h.diff(u)+3*(A*u**2+B*u*t+D*t**2)).expand() == 0
        if q != 1:
            rho2 = sp.simplify((e/g.diff(u, a, b))**2)
            assert rho2 == (0 if q == -1 else -sp.Rational(1, 36))
            assert (h.diff(u).subs({u: t, t: u}, simultaneous=True)
                    +3*(D*u**2+B*u*t+A*t**2)).expand() == 0
    print('All four phases, quadratic derivatives and unordered marked pair checked')


def _monomials(entries):
    """Contract four copies, with each determinant omitting one copy."""
    def sign(v):
        return (-1)**sum(a > b for i, a in enumerate(v) for b in v[i+1:])
    counts = Counter()
    for pi in product(permutations(range(3)), repeat=4):
        term = tuple(sorted(tuple(sorted(pi[i][j-(i < j)] for i in range(4) if i != j))
                            for j in range(4)))
        if all(p in entries for p in term):
            counts[term] += sp.prod(sign(p) for p in pi)
    return counts


def verify_aronhold():
    a, b, c, d = sp.symbols('a b c d')
    weierstrass = {(0, 0, 0): -1, (0, 2, 2): -a/3, (1, 1, 2): sp.Rational(1, 3),
                   (2, 2, 2): -b}
    hesse = {(i, i, i): c for i in range(3)}
    hesse[(0, 1, 2)] = d/2
    for terms, value in [(hesse, d**4-8*d*c**3), (weierstrass, -16*a/27)]:
        counts = _monomials(terms)
        det = sum(n*sp.prod(terms[i] for i in group) for group, n in counts.items())
        assert (2*det/3-value).expand() == 0
    assert list(counts.values()) == [-24]
    assert (81*2*det/3+48*a).expand() == 0
    print('Aronhold contraction agrees with the Hesse normalization and c4 = 81 I/e^4')


if __name__ == '__main__':
    verify_marks()
    verify_aronhold()
