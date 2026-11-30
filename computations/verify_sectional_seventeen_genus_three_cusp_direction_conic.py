"""Check Cremona factors, endpoint ranks and eight-centre exceptions for a cuspidal net."""

from itertools import combinations_with_replacement

import sympy as sp


def check_initial_forms():
    u, v, t, a, b, c, delta, z = sp.symbols('u v t a b c delta z')
    x, y, w = u*v, u*t, v*t
    conic = a*u**2 + b*u*v - c*v*t
    pulled = t*(x*(a*y+b*w)-c*w**2)
    assert sp.expand(pulled - t**2*v*conic) == 0
    assert sp.factor(sp.hessian(conic, (u, v, t)).det()) == -2*a*c**2
    cubic = delta*u*u*v+a*u*u*t+b*u*v*t-c*v*t*t
    assert sp.expand(t*delta*x*x+pulled-t*v*cubic) == 0
    for component in (cubic, conic):
        assert sp.diff(component, v).subs({u:0, v:0, t:1}) == -c
    # The branch (t,w^j) gives a line of multiplicity j through the L direction.
    assert sp.Matrix([[1, 2, z], [0, 0, 1]]).rank() == 2


def check_adjacent_jump():
    for size in range(2, 9):
        for entries in combinations_with_replacement((0, 1, 2), size):
            seq = entries[::-1]
            if not 1 <= seq.count(2) == seq.count(0) <= 2:
                continue
            for i in range(size-1):
                weight = sum(b-1 for b in seq[:i+1])
                if seq[i]-seq[i+1] == 2 and weight == 1:
                    assert seq == (2, 0)
            if seq.count(2) == 1:
                assert seq[-2] > 0


if __name__ == '__main__':
    check_initial_forms()
    check_adjacent_jump()
    print('PASS: Cremona factors and conductor-direction derivatives, multiplicity-one exceptional jump')
