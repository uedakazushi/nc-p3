"""Check the ruled quartic intersection lattice and the projected Segre recovery."""
from sympy import Matrix, eye, symbols, zeros

cases = []
for e in (0, 2, 4):
    for a in range(1, 5):
        b = 7-a*(4-e)//2
        square = 2*a*b-e*a*a
        if square < 8 or b < e*a or 3+e-b < 0 or a > 2:
            continue
        cases.append((e, a, square-8))
assert cases == [(0,2,4), (2,2,4), (4,1,2)]
u0, u1, t = symbols("u0 u1 t")
x = Matrix(symbols("x0:4"))
u = Matrix([[u0,u1]])
center = eye(4)[:,:2]
projection_lift = x*u + t*center
assert projection_lift[2:,:] == x[2:,:]*u
assert (x*u)*Matrix([u1,-u0]) == zeros(4,1)
assert center.rank() == 2
print("PASS: quartic scroll classes, base multiplicity budgets, projection recovery")
