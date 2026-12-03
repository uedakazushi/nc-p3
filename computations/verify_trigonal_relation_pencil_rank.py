"""Exact pencil controls; no instance is asserted to be a regular window."""
from itertools import combinations
from sympy import Matrix, Poly, expand, gcd_list, groebner, prod, symbols, zeros

s,t = symbols('s t')
x = Matrix(symbols('x:4'))
C = Matrix([[s,t,0,0], [0,0,s,0], [0,0,t,0], [0,0,0,s], [0,0,0,t]])
A,B = C.subs({s:1,t:0}), C.subs({s:0,t:1})
assert C*Matrix([-t,s,0,0]) == zeros(5,1)
assert A.row_join(B).rank() == 5 and A.col_join(B).rank() == 4
p,q = A*x,B*x
lam = Matrix([1,2,3,4,5])
f = p.dot(lam)*q-q.dot(lam)*p
assert expand(f[1]*f[4]-f[2]*f[3]) == 0 and expand(lam.dot(f)) == 0
for d in range(4):
    eta = 4-d
    regular = [s-i*t for i in range(d)]
    matrix = zeros(5,4)
    for j in range(eta):
        matrix[j,j] = s
        matrix[j+1,j] = t
    for j,entry in enumerate(regular):
        matrix[eta+1+j,eta+j] = entry
    minors = [(-1)**i*matrix[[k for k in range(5) if k != i],:].det() for i in range(5)]
    g = gcd_list(minors)
    assert Poly(g,s,t).total_degree() == d
    coeffs = [Poly(v,s,t).exquo(Poly(g,s,t)) for v in minors]
    basis = Matrix([[p.coeff_monomial(s**i*t**(eta-i)) for i in range(eta+1)] for p in coeffs])
    assert basis.rank() == eta+1
    assert (Matrix([minors])*matrix).applyfunc(expand) == zeros(1,4)
    for i in range(d):
        assert matrix.subs({s:i,t:1}).rank() == 3
# A rank-two value consumes two simple elementary divisors.
matrix = Matrix([[s,0,0,0],[t,0,0,0],[0,s,0,0],[0,0,s,0],[0,0,0,s-t]])
assert matrix.subs({s:0,t:1}).rank() == 2
assert matrix.subs({s:1,t:1}).rank() == 3
assert expand(gcd_list([matrix[list(rows),:].det() for rows in combinations(range(5),4)])-s*s*(s-t)) == 0
print('PASS: rank-three quadratic obstruction, four full-rank pencil degrees, complete binary minors, and rank-two multiplicity.')

# Dual torsion of a (1,2) elementary-divisor pair: the long chart has an
# extra length-one section supported at its origin.
z = symbols('z')
chart = groebner([s*z,s**2],s,z)
assert chart.reduce(s)[1] == s
assert chart.reduce(s*z)[1] == chart.reduce(s*s)[1] == 0
print('PASS: the (1,2) input-kernel chart has a nonzero length-one embedded contribution.')

# A rank-four pencil of each degree, restricted to a fixed four-space of
# targets. The target polynomial has exactly eta distinct rational roots,
# and each root reconstructs a different input by linear equations.
for eta in range(1,5):
    d = 4-eta
    matrix = zeros(5,4)
    for j in range(eta):
        matrix[j,j],matrix[j+1,j] = s,t
    for j in range(d):
        matrix[eta+1+j,eta+j] = s-(j+8)*t
    binary = Poly(prod(s-i*t for i in range(1,eta+1)), s,t)
    target = Matrix([(-1)**i*binary.coeff_monomial(s**i*t**(eta-i)) for i in range(eta+1)] + [1]*d)
    # A target hyperplane killing target, but not identically zero on the pencil.
    lam = Matrix([target[1],-target[0],0,0,0])+Matrix([target[4],0,0,0,-target[0]])
    assert lam.dot(target) == 0
    G1,G2 = matrix.subs({s:1,t:0}),matrix.subs({s:0,t:1})
    recovered = []
    for i in range(1,eta+1):
        value = matrix.subs({s:i,t:1})
        v,free = value.gauss_jordan_solve(target)
        assert free.rows == 0 and lam.dot(G1*v) != 0
        output = lam.dot(G1*v)*G2*v-lam.dot(G2*v)*G1*v
        assert output == lam.dot(G1*v)*target
        recovered.append(v)
    assert all(Matrix.hstack(v,w).rank()==2 for v,w in combinations(recovered,2))
print('PASS: binary-form inversion and distinct reconstructed inputs in all four degrees.')
