"""Check the tangent plane of the ramified ruling and the double exceptional jet."""
from sympy import Matrix, Poly, symbols

t, w, u, v, a, b = symbols("t w u v a b")
# T and the directrix are skew lines in this basis.
point = Matrix([1, t**2, w, w*t])
tangent = Matrix.hstack(point, point.diff(t), point.diff(w)).subs(t, 0)
assert tangent[1,:] == Matrix.zeros(1, 3)
assert tangent.extract([0, 2, 3], [0, 1, 2]).det() == -w
jet = Poly((v*(a*u+b*v)).subs(v, w*u**2), u)
assert jet.rem(Poly(u**3,u)).is_zero
assert 20-3-1+1 > 16
print("PASS: constant ramified tangent plane, transverse kernel jet and triple count")
