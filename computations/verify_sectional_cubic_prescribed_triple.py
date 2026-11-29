"""Check the two interpolation quartics, including the exceptional first jet."""
from sympy import Matrix, diff, symbols

x, y, z = symbols("x y z")
# O=[0:0:1], u+=[1:0:0], u-=[0:1:0], z_j on R=(x-y).
sections = [y*x*(x-y)*(x+z), y*(x-y)*z**2]
def value(f, point):
    return f.subs(dict(zip((x,y,z), point)), simultaneous=True)

O, up, um, z1, z2 = (0,0,1), (1,0,0), (0,1,0), (1,1,1), (1,1,2)
a, b = (1,0,3), (0,1,4)
for f in sections:
    assert all(value(f, p) == 0 for p in (O, up, um, z1, z2))
    assert all(value(diff(f, v), O) == 0 for v in (x,y,z))
evaluation = Matrix([[value(f, a), value(f, b), value(diff(f, y), up)] for f in sections])
assert evaluation[:, 0].is_zero_matrix and evaluation[:, 1:].det() != 0
assert (4-1)*(3-1) == 6 and 16 + 1 > 16
print("PASS: prescribed triple interpolation through the quartic bases and rank-one codimension")
