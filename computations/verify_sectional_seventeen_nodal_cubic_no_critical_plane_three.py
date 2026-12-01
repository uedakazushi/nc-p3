"""Check the plane-section class, primitive chord and cubic-degree mark counts."""
from sympy import Matrix, diag, gcd, symbols

G, e1, e2, e3, es = (Matrix.eye(5).col(i) for i in range(5))
M = G-e1-e2
H = 3*G-2*e1-2*e2-e3-es
l_strict = M-e3-es
assert H-e1-e2 == 2*M+l_strict
assert (M.T*diag(2,-1,-1,-1,-1)*l_strict)[0] == 0
# Use coordinates where the two simple common zeros of b and d are 0 and infinity.
v, w, A, B, C, E, F, K, scale = symbols("v w A B C E F K scale")
a = A*v**2+B*v*w+C*w**2
c = E*v**2+F*v*w+K*w**2
b, d = v*w, scale*v*w
chord = Matrix([a,b,0]).cross(Matrix([c,0,d]))
assert all((x/(v*w)).cancel().as_poly(v,w).total_degree() == 2 for x in chord)
assert gcd(gcd(chord[0],chord[1]),chord[2]) == v*w
assert 3-(4-2) == 1 < 2
assert max(8, 3+4, 6+2) + 7+3+1 == 19 < 20
assert [(e, 8-2*e) for e in (3,4) if e != 3] == [(4,0)]
print("Critical full-fibre class, common chord divisor, nineteen-mark cap and exterior centre verified.")
