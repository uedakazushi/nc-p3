"""Exact local exterior-power and surface intersection controls for the inverse ruling."""
from itertools import combinations
from sympy import Matrix, Poly, expand, symbols

s, v = symbols('s v')
k = Matrix([[0, 0, 0, 1]])
a = Matrix([[1, 0, 0, 0]])
b = Matrix([[0, 1, 0, 0]])
L1, M1, L2, M2 = [
    Matrix([row]) for row in [(1, 2, 3, 0), (2, 1, 4, 0), (0, 2, 1, 0), (4, 1, 3, 0)]
]
for h, j in [(1, 1), (1, 2), (1, 3), (2, 1), (3, 1)]:
    g = h - 1
    R = Matrix.vstack(k + s**h*L1 + v*s**g*L2,
                      s**(h+1)*M1 + v*(k + s**h*M2),
                      -a - v*s**(j-1)*b)
    special = Matrix.vstack(L2, k, -a - (v*b if j == 1 else 0*b))
    for indices in combinations(range(4), 3):
        f = Poly(R[:, indices].det(), s, v)
        remaining = f.exquo(Poly(s**g,s,v)).as_expr()
        assert expand(remaining.subs(s,0) - v**2*special[:,indices].det()) == 0
        assert all(i+j >= 2 for (i,j), coeff in Poly(remaining,s,v).terms() if coeff)

for e, d, expected in [(0,3,(18,4)), (2,6,(18,4)), (1,4,(15,3))]:
    square = -9*e + 6*d
    canonical = 3*(e-2) - 2*d
    assert (square,1+(square+canonical)//2) == expected
    double = expected[1] - 3
    simple = square - 8 - 4*double
    assert (double,simple) == ((0,7) if e == 1 else (1,6))

# A symmetric rank-one value with a common derivative radical. After
# Schur reduction, only the upper quadratic term times the lower determinant
# contributes in degree four, for arbitrary higher terms.
t = symbols('t')
c, d, e, f, g, h = symbols('c d e f g h')
block = Matrix([[c*t**2, d*t**2, e*t**2],
                [d*t**2, f*t, g*t], [e*t**2, g*t, h*t]])
assert expand(block.det()).coeff(t,4) == expand(c*(f*h-g**2))
print('PASS inverse conic double centre, inverse surface invariants, and fourth tangent term.')

# Ternary conics through the projected base point. The dimension-nine bound
# in the (3,3,5) exclusion is sharp as linear algebra.
x, y, z = symbols('x y z')
quadrics = [x*x, y*y, x*z, y*z]
cubics = [Poly(q*w,x,y,z) for q in quadrics for w in (x,y,z)]
monomials = sorted(set().union(*(p.monoms() for p in cubics)))
coeffs = Matrix([[p.coeff_monomial(m) for p in cubics] for m in monomials])
assert (0,0,3) not in monomials and coeffs.rank() == 9
assert len(coeffs.nullspace()) == 3
print('PASS ternary cubic multiplication bound and three independent linear syzygies.')
