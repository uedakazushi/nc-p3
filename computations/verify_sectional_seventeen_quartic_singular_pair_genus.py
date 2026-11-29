"""Check the blowup jet and the branch-divisor and genus budgets in characteristic zero."""
from itertools import combinations_with_replacement

from sympy import Poly, discriminant, expand, symbols

s, x, y, v, e = symbols("s x y v e")
a, b, c, d, h, i, j = symbols("a b c d h i j")
cubic = s * (a*x**2 + b*x*y + c*y**2) + d*x**3 + h*x**2*y + i*x*y**2 + j*y**3
strict = expand(((x**2 + cubic).subs(x, v*y))/y**2)
origin = {s: 0, v: 0, y: 0}
assert [strict.diff(t).subs(origin) for t in (s, y)] == [c, j]
assert cubic.subs({c: 0, j: 0, x: 0}) == 0
# A smooth transverse Cartier slice leaves no pure cubic on the double tangent.
assert Poly((x**2 + cubic).subs({s: e*y, c: 0, j: 0}).subs(x, 0), y).is_zero
assert [(g, 7-a-2, 4-g) for g, a in [(3, 3), (4, 5)]] == [(3, 2, 1), (4, 0, 0)]
types = [p for n in range(1, 5) for p in combinations_with_replacement(range(1, 5), n)
         if sum(p) == 4 and sum(i % 2 for i in p) == 2]
assert types == [(1, 3), (1, 1, 2)]
assert expand(discriminant(e*(a*v**2+b*v+c), v) - e**2*(b**2-4*a*c)) == 0
print("PASS: double-plane cubic jet, genus defect, branch partitions and vertical-square factor")
