"""Check the stationary minor, the linear syzygy bound and the cubic projections."""
from sympy import Matrix, symbols, expand, Poly, gcd
z, a, b, c, d, u, v = symbols("z a b c d u v")
minor = Matrix([[a*z*z, b*z+c*z*z], [b*z+c*z*z, d*z]])
assert expand(minor.det()).coeff(z, 2) == -b*b
# Sample base-free quadratic pair, with all four linear multiples independent.
forms = (u*u, v*v)
cubics = [Poly(line*f,u,v) for f in forms for line in (u,v)]
assert Matrix([[c.coeff_monomial(u**i*v**(3-i)) for i in range(4)]
               for c in cubics]).rank() == 4
X, Y, Z = u**3, u*v*v, v**3
assert gcd(X,Y) == u and gcd(Y,Z) == v*v
print("PASS: rank-one Schur minor and the degree-two versus degree-one projections")
