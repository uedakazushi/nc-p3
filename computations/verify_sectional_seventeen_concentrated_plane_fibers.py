"""Check conic plane degrees, marked point budgets and the doubled chord."""
from sympy import Matrix, symbols

s, t, y, z = symbols("s t y z")
conic = Matrix([y**2, y*z, z**2])
tangent = Matrix([t**2, -2*s*t, s**2])
assert (tangent.dot(conic) - (t*y-s*z)**2).expand() == 0
for degree in range(2, 5):
    chord_roots = degree-2
    remaining_fibers = 2-chord_roots
    assert remaining_fibers == 4-degree
assert [d for d in (3, 4) if 4-d >= 1] == [3]
assert 20-6-3*(5-2)-3 > 0
assert 20-7-3-2 == 8
assert 20-6-3-2 == 9 > 8
print("Concentrated plane fibers: doubled chord, degree and residual counts verified.")
