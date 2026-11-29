"""Verify the conic plane and mark budgets, including a coincident chord."""
from sympy import Matrix, expand, symbols
assert 8-3 == 5 and 8-4 == 4
assert [3+4+3*(5-d) for d in (1, 2)] == [19, 16]
assert [d for d in range(2, 7) if 4+2*(d-2) <= 8] == [2, 3, 4]
a,b,c,d,u,v = symbols("a b c d u v")
point = Matrix([u*u,u*v,v*v])
chord = Matrix([b*d,-a*d-b*c,a*c])
assert expand(chord.dot(point)-(b*u-a*v)*(d*u-c*v)) == 0
assert expand(chord.dot(point).subs({c:a,d:b})-(b*u-a*v)**2) == 0
assert 8 - 2*2 == 4 > 3
assert 6 + 3*(5-2) + 4 == 19 < 20
print("PASS: relative conic evaluation, mark deficit, chord specialization and plane degrees")
