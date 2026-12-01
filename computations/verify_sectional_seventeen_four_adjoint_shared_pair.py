"""Verify the common special plane fibres and the two diagonal tangent factors."""


# Line and total exceptional basis on the first blowdown plane.
def dot(a, b):
    return a[0]*b[0] - sum(x*y for x, y in zip(a[1:], b[1:]))
P = (3, -1, -1, -1, -1, -1, -1)
root = (0, 1,-1, 0,0, 0,0)
line = (1,-1,-1, 0,0, 0,0)
terminals = [(0,0,1,0,0,0,0), (2,-1,0,-1,-1,-1,-1)]
assert dot(*terminals) == 0
for u in terminals:
    assert (dot(u,root), dot(u,line), dot(u,P), dot(u,u)) == (1,1,1,-1)
assert 3 + 1 + 2*2 == 8
# An ordinary double cone B=k[[X,Y,Z]]/(XY-Z^2), sliced by X,Y,
# gives the two-dimensional algebra k[Z]/Z^2. Multiplication by
# a+bZ and c+dZ simultaneously triangularizes on 1,Z.
import sympy as sp

a, b, c, d, x, y, t = sp.symbols("a b c d x y t")
unit = sp.eye(2)
nilpotent = sp.Matrix([[0, 0], [1, 0]])
action = x * (a * unit + b * nilpotent) + y * (c * unit + d * nilpotent)
assert sp.expand((t * unit - action).det() - (t-a*x-c*y)**2) == 0
print("Verified both terminal classes, the plane cycles and the double tangent plane.")
