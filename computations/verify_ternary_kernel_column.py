"""Check the two-point ternary column and elimination identities over Q."""
from itertools import combinations
from sympy import Matrix, Poly, expand, symbols

x, y, z = variables = symbols('x y z')
quadrics = Matrix([[x*z, y*z, z**2, x*y]])
columns = [Poly(q*v,*variables) for q in quadrics for v in variables]
monomials = sorted(set().union(*(c.monoms() for c in columns)))
multiplication = Matrix([[c.coeff_monomial(m) for c in columns] for m in monomials])
T = Matrix.hstack(*multiplication.nullspace())
assert multiplication.rank() == 8 and T.cols == 4
values = [T[[3*j+i for j in range(4)], :] for i in (0,1)]
assert [v.rank() for v in values] == [2,2]
assert Matrix.vstack(*values).rank() == 4
for i in (0,1):
    complement = Matrix.hstack(*values[i].nullspace())
    assert (values[1-i]*complement).rank() == 2

u = symbols('a:5')
v = symbols('b:5')
first = [u[0]*v[j]-v[0]*u[j] for j in range(5)]
for a,b in combinations(range(1,5),2):
    minor = u[a]*v[b]-v[a]*u[b]
    for row in (u,v):
        assert expand(row[0]*minor-row[a]*first[b]+row[b]*first[a]) == 0
print('PASS: four ternary linear syzygies, independent rank-two evaluations, and both minor containments.')
u0, u1, u2, u3 = quadrics
assert expand(u0*u1-u2*u3) == 0
quadric_products = [Poly(quadrics[a]*quadrics[b],*variables) for a in range(4) for b in range(a,4)]
coefficients = sorted(set().union(*(p.monoms() for p in quadric_products)))
assert Matrix([[p.coeff_monomial(m) for p in quadric_products] for m in coefficients]).rank() == 9
print('PASS: the two-point conic space has exactly one quadratic relation, forbidden by opposite cubic interpolation.')

# The other length-two scheme has point [1:0:0] and tangent in the y-direction.
doubled = (x*z, y*y, y*z, z*z)
for q in doubled:
    assert q.subs({x:1,y:0,z:0}) == q.diff(y).subs({x:1,y:0,z:0}) == 0
assert expand(doubled[2]**2-doubled[1]*doubled[3]) == 0
# On a nonreduced factor, s^2 Q=0 need not imply sQ=0.
t = symbols('t')
assert Poly(t*t,t).rem(Poly(t*t,t)).is_zero
assert not Poly(t,t).rem(Poly(t*t,t)).is_zero
print('PASS: double base point relation and the nilpotent exception in the Artin support argument.')
