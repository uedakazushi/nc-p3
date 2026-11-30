"""Check the factored Schur conic and multiplicity-two exceptional case."""

from itertools import combinations_with_replacement, product

import sympy as sp


def check_factors():
    u, v, t, a, b, c, d = sp.symbols('u v t a b c d')
    X, Y, Z = u*v, u*t, v*t
    first = a*X+b*Y+c*Z
    assert sp.factor(sp.hessian(first, (u,v,t)).det()) == 2*a*b*c
    assert sp.expand(t*first*(b*Y+c*Z) - t**2*first*(b*u+c*v)) == 0
    assert sp.expand(t*first*X - t*u*v*first) == 0
    assert sp.diff(first, u).subs({u:0,v:0,t:1}) == b
    # Two polar factors on X=0 give a square iff their linear parts are proportional.
    B, C = sp.symbols('B C')
    assert sp.expand(sp.discriminant((b*u+c)*(B*u+C), u)-(b*C-B*c)**2) == 0


def check_central_coefficient():
    found = set()
    for size in range(2, 9):
        for entries in combinations_with_replacement((0, 1, 2), size):
            seq = entries[::-1]
            if not 1 <= seq.count(2) == seq.count(0) <= 2:
                continue
            for i in range(size-1):
                if seq[i]-seq[i+1] == 2 and sum(b-1 for b in seq[:i+1]) == 2:
                    found.add(seq)
    assert found == {(2, 2, 0, 0)}


def check_fixed_pencils():
    for degree in (1, 2):
        for mult in product(range(degree+1), repeat=5):
            if sum(mult) == 2*degree and sum(mult[:4]) == degree:
                assert mult[4] == degree


if __name__ == '__main__':
    check_factors()
    check_central_coefficient()
    check_fixed_pencils()
    print('PASS: nonlinear factors, common transverse tangent, unique doubled-conic chain')
