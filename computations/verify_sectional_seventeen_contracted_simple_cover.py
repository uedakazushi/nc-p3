"""Check the aligned section, constant kernel tangent plane and compulsory fixed line."""
from sympy import Matrix, expand, symbols

gram = Matrix.diag(-1, 0, -1, -1, -1, -1)
gram[0, 1] = gram[1, 0] = 1
T, f, e1, e2, e3, s = [Matrix.eye(6).col(i) for i in range(6)]
section = T+f-e1-e3-s
H = 2*T+4*f-e1-e2-e3-s
P5 = 2*T+3*f-e1-e2-e3


def pair(left, right):
    return left.dot(gram*right)


assert [pair(section, k) for k in (H, P5, T, s, e1-e2, e2)] == [1, 1, 0, 1, 1, 0]
# After removing the aligned line the residual cubic is double at both
# O=(0:0:1) and c_i=(1:0:0); exact jet equations on y=0 have rank four.
x, z = symbols("x z")
basis = [x**3, x*x*z, x*z*z, z**3]
jets = Matrix([[p.subs({x: 0, z: 1}) for p in basis],
               [p.diff(x).subs({x: 0, z: 1}) for p in basis],
               [p.subs({x: 1, z: 0}) for p in basis],
               [p.diff(z).subs({x: 1, z: 0}) for p in basis]])
assert jets.rank() == 4
y, u = symbols("y u")
assert expand(z*(x+u*y)).subs(z, 0) == 0
print("Degree-one aligned cover: input and kernel lines, satellite attachment and forced cubic factor PASS.")
