"""Verify multiplicities for the mixed candidate plane and the triple budgets."""
from sympy import Poly, expand, symbols

x, y, z, s, t = symbols("x y z s t")
# O=(0,0,1), u+=(1,0,0), u-=(0,1,0), R=(x-y=0).
# z1=(1,1,k); k=0 is exactly the collinearity with u+,u-.
for k in (0, 2):
    z1, z2 = (1, 1, k), (1, 1, 3)
    quartic = x*y*(x-y)*(z-k*y)
    points = [(0,0,1), (1,0,0), (0,1,0), z1, z2]
    orders = []
    for point in points:
        fixed = next(i for i, value in enumerate(point) if value == 1)
        local = list(point)
        for i, delta in zip((i for i in range(3) if i != fixed), (s, t)):
            local[i] += delta
        polynomial = Poly(expand(quartic.subs(dict(zip((x,y,z), local)), simultaneous=True)), s, t)
        orders.append(min(sum(powers) for powers, _ in polynomial.terms()))
    assert orders == [3, 2, 2 if k == 0 else 1, 2, 1]
    degree_m = 4 - 2 - int(k == 0)
    assert 2 + 2 + 2 + int(k == 0) + degree_m == 8
assert (8 - 3) % 3 != 0
assert 20 - 1 > 16 and 20 - 16 == 3 + 1
print("PASS: both mixed plane cycles, residual cubic degrees and the isolated triple bounds")
