"""Check the conductor conic restriction and the symmetric plane block."""

from sympy import Matrix, Poly, factor, symbols

s, t, w, k, gamma = symbols("s t w k gamma")
for f in (w**2-s*t, w**2-s**2, w**2):
    # (0:0:1) is the projection center; reduce modulo the monic conic.
    for l in (s, t, w):
        rem = Poly(t*l, w).rem(Poly(f, w)).as_expr()
        assert rem == t*l
    assert f.subs({s: 0, t: 0, w: 1}) == 1
    block = k*Matrix([[t**2, -s*t], [-s*t, s**2]]) + Matrix.diag(0, gamma*f)
    assert (block*Matrix([s, t]) - Matrix([0, gamma*t*f])).applyfunc(lambda p: p.expand()) == Matrix.zeros(2, 1)
    assert (block.det()-k*gamma*t**2*f).expand() == 0
print("PASS: conductor restriction and plane-column identities for smooth, split and double conics")

# On a projection fiber s=1, t=u, test the functions 1,w in the
# two-dimensional fiber algebra, including the double root w^2=0.
u = symbols("u")
for relation in (w**2-u, w**2-1, w**2):
    coefficients = []
    for coordinate in (s, t, w):
        polynomial = Poly(coordinate.subs({s: 1, t: u}), w)
        remainder = polynomial.rem(Poly(relation, w))
        coefficients.append(Matrix([remainder.nth(0), remainder.nth(1)]))
    assert Matrix.hstack(*coefficients[:2]).rank() == 1
    assert Matrix.hstack(*coefficients).rank() == 2

# Check both determinant factorizations with independent symbolic entries.
l, m, u, z, n, F = symbols("l m u z n F")
E = Matrix([[k, l, m], [l, u, z], [m, z, n]])
change = Matrix([[t, -s, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [0, 1, 0, 0]])
plane = change.T * Matrix.diag(E, gamma*F) * change
assert factor(plane.det(method="domain-ge") - gamma*t**2*F*E.det()) == 0
S = Matrix([[u, z], [z, n]]) - Matrix([l, m])*Matrix([[l, m]])/k
assert (E.adjugate()[1:, 1:] - k*S.adjugate()).applyfunc(factor).is_zero_matrix
perpendicular = Matrix([-m, l])
assert E.subs(k, 0).adjugate()[1:, 1:] == -perpendicular*perpendicular.T
isotropic = Matrix([
    [k*t**2, -k*t*s, t*l, t*m],
    [-k*t*s, k*s**2, F-s*l, -s*m],
    [t*l, F-s*l, u, z],
    [t*m, -s*m, z, n],
])
assert factor(isotropic.det(method="domain-ge") + t**2*F**2*(k*n-m**2)) == 0
print("PASS: generic symbolic determinants and adjugate blocks in both scalar cases")
