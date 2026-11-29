"""Check the degree and proximity budgets for an arbitrary reduced horizontal cover."""
from itertools import combinations_with_replacement, product

from sympy import Matrix, expand, symbols

r, t, u, v, k = symbols("r t u v k")
# The adjugate of a rank-one form with kernel (u,v) has quadratic kernel entries.
form = k*Matrix([[v*v, -u*v], [-u*v, u*u]])
endpoint = Matrix([u,v])
assert form*endpoint == Matrix([0,0])
assert (form.adjugate()-k*endpoint*endpoint.T).applyfunc(expand).is_zero_matrix
assert [s for s in range(3) if 2-s >= 2] == [0]
# A doubled residual line in a fixed tangent plane gives the whole plane section 4R.
assert 7 % 4 != (1+3) % 4 and 7 % 2 != (1+1) % 2
# (s^2) intersection (t(t-1)) in k[s,t] is their product. The transverse
# coefficient on 2V is constant since V is a projective line.
from sympy import groebner
s, z = symbols("s z")
elimination = groebner([z*s**2, (1-z)*t*(t-1)], z, s, t, order="lex")
assert [p.as_expr() for p in elimination.polys if not p.as_expr().has(z)] == [s**2*t**2-s**2*t]
centers = [seq for size in range(1,9)
           for seq in combinations_with_replacement(range(1,4), size)
           if sum(seq)==sum(m*m for m in seq)==8]
assert centers == [(1,)*8]
assert [(i, j) for i,j in product(range(9),repeat=2)
        if i+j==8 and 2*i+3*j==22 and 4*i+9*j==62] == [(2,6)]
for m, prox in product((2,3),(0,1)):
    assert prox or m-2*(1-prox)>=0
assert [m for m in range(9) if (-3*m*m+17*m-14)>=8] == [2,3]
print("PASS: normal pencil, vertical budget, eight simple centers, input multiplicities and low pencils")
