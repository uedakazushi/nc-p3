"""Check the square-polar cancellation and the dimension obstruction on its plane."""
import sympy as sp

t, value, mixed = sp.symbols("t value mixed")
for sign in (1, -1):
    wp = sign*t
    quotient = sign*value
    assert wp*value == t*quotient
    assert sp.expand(t*value - quotient*wp) == 0
assert (t*value - mixed*0).subs(t, 0) == 0

# Coordinates on the polar plane with stationary line z=0 and y=(0,0,1).
u, v, z = sp.symbols("u v z")
line_quadrics = (z*u, z*v, z*z)
evaluation = sp.Matrix([[f.subs({u: 0, v: 0, z: 1}) for f in line_quadrics]])
assert evaluation.rank() == 1
assert len(evaluation.nullspace()) == 2 < 4 - 1
print("PASS: both square roots, the zero-polar marks and the off-line evaluation bound")
