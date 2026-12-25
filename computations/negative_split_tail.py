"""Double plane replacement of the cusp in a stable Enriques pair.

Check the invariant algebra and special fiber by elimination over QQ.
F can first be treated as a free parameter on the base.
"""
from fractions import Fraction
from sympy import QQ, expand, groebner, symbols

l, m, h, x, u, v, s, z, w, F, t = symbols('l m h x u v s z w F t')


def normal(polys, variables):
    return list(groebner(polys, *variables, order='lex', domain=QQ))


def eliminate(polys, kill, keep):
    gb = normal(polys, (*kill, *keep))
    return [p for p in gb if not p.has(*kill)]


def equations():
    return [x*u-s**2, z**2-x*F, w**2-u*F, z*w-s*F, u*z-s*w, x*w-s*z]


def invariants():
    keep = (z, w, x, u, s, F)
    graph = [x-l*l, u-m*m, s-l*m, h*h-F, z-l*h, w-m*h]
    basis = eliminate(graph, (l, m, h), keep)
    assert basis == normal(equations(), keep)
    return basis


def central(f=F):
    # The intersection of the two component ideals, using t as a selector.
    keep = (z, w, x, u, v, F)
    main = [u, w, z**2-x*f]
    plane = [x, z, w**2-u*f]
    ideal = [t*p for p in main]+[(1-t)*p for p in plane]
    basis = eliminate(ideal, (t,), keep)
    assert basis == normal([p.subs({s: 0, F: f}) for p in equations()], keep)
    return basis


def charts(a, b, c):
    return ((1-u*a)*(v-u*b)*(v-u*c),
            (v-u*a)*(1-u*b)*(1-u*c))


def volumes(e):
    q = e-Fraction(1, 2)
    # Main downstairs, new double plane, total.
    return 2*e**2-2*q**2, 2*q**2, 2*e**2


if __name__ == '__main__':
    print('Invariant and central bases:', len(invariants()), len(central()))
    patterns = [(1, 2, 3), (1, 1, 3), (1, 2, 2), (0, 0, 1), (1, 0, 0)]
    for p in patterns:
        for f in charts(*p):
            central(expand(f))
    print('Gluing charts:', 2*len(patterns))
    for e in [Fraction(1, 2), Fraction(3, 4), Fraction(1)]:
        print(e, *volumes(e))
