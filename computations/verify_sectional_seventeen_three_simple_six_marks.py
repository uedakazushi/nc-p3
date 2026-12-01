"""Audit the six-column-mark budget and the two plane determinant factorizations."""
from itertools import product
import sympy as sp


def overlap_marked(first, second):
    for crossing in (0, 1):
        if first >= crossing and second >= crossing:
            yield first + second - crossing, crossing


for first, second in product(range(4), repeat=2):
    for total, crossing in overlap_marked(first, second):
        if total == 5:
            assert 3 in (first, second)
            assert not crossing or (first, second) == (3, 3)
        if total >= 6:
            assert (first, second, crossing) == (3, 3, 0)
assert 1 + 3 + 1 < 6  # support of the impossible quadratic

g, a, b, c, d, e, f, k = sp.symbols('g a b c d e f k')
M = sp.Matrix([[a,b,c],[b,d,e],[c,e,f]])
assert sp.diag(k*g, M).det() == k*g*M.det()
plane = sp.Matrix([[0,g,0,0],[g,a,b,c],[0,b,d,e],[0,c,e,f]])
assert sp.expand(plane.det() + g**2*(d*f-e**2)) == 0
l, t, B, C, E, G, K, F = sp.symbols('l t B C E G K F')
relative = sp.Matrix([[l*B,l*t*K,l*C],[l*t*K,t*E,t*G],[l*C,t*G,F]])
quartic = sp.cancel(relative.det() / (l*t))
assert sp.expand(quartic.subs({l:0,t:0}) - B*E*F) == 0
assert 2 + 1 + 1 > 5 - 2  # node/cusp embedded tangent dimension
print('Two three-mark lines, crossing unmarked; the two quartic residual formulas checked.')
