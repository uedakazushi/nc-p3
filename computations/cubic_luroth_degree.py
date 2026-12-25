"""Smooth determinant differential and the multiplicity in the pentalateral norm."""

from functools import cache
from itertools import combinations_with_replacement
from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic_polar_net import Q, net, alternating


def rank(rows, degree):
    monomials = sorted(sp.itermonomials(Q, degree, degree), key=sp.default_sort_key)
    polynomials = [sp.Poly(r, *Q) for r in rows]
    return sp.Matrix([[r.coeff_monomial(m) for m in monomials]
                      for r in polynomials]).to_DM().rank()


@cache
def ranks():
    a = sum((q*m for q, m in zip(Q, net())), sp.zeros(4)).adjugate()
    rows = [a[i, j] for i, j in combinations_with_replacement(range(4), 2)]
    return rank(rows, 3), rank([t*g for t in Q for g in rows], 4)


def pfaffian(a):
    @cache
    def at(I):
        if not I:
            return 1
        return sum((-1)**(i-1)*a[I[0], I[i]]*at(I[1:i]+I[i+1:]) for i in range(1, len(I)))
    return sp.expand(at(tuple(range(a.rows))))


def pf_test():
    a, b, c = net()
    t = sp.Symbol('t')
    m = alternating((a+sp.diag(0, 0, t, 0), b, c))
    s = sp.diag(2, 3, 1, -1)
    u = sp.diag(s, s, s)
    return pfaffian(m), sp.expand(pfaffian(u.T*m*u)-s.det()**3*pfaffian(m))


def orbit(bits):
    """Even subsets modulo complementation, with representatives avoiding 7."""
    def swap(v, i):
        if ((v >> i) ^ (v >> (i+1))) & 1:
            v ^= 3 << i
        return min(v, v ^ 255)

    found = {bits}
    pending = [bits]
    while pending:
        v = pending.pop()
        for i in range(7):
            w = swap(v, i)
            if w not in found:
                found.add(w)
                pending.append(w)
    return found


if __name__ == '__main__':
    print('cubic cofactors, differential:', ranks())
    print('first variation and congruence difference:', pf_test())
    print('orbit lengths:', [len(orbit(t)) for t in (0, 3, 15)])
    print('norm degree and reduced degree:', 36*12//4, 36*12//8)
