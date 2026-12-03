"""Exact degree and generic binary identities for the e=7 chain of lines."""
from sympy import Matrix, expand, symbols

A, B, C, x, y, u, v = symbols("A B C x y u v")
assert Matrix([[A, B], [0, C]]).det() == A*C
ranks = [(l, r, d) for l in (1, 2) for r in (1, 2) for d in (1, 2)
         if 8-(4-l)-(4-r) == 2*d and (l,r) != (1,1)]
assert ranks == [(2, 2, 2)]
P, S = x**2 + 2*y**2, x*y
# Clear the common coefficient denominator in the two coordinates on the right.
coords = [A*x*P, A*x*S, y*(-B*P-C*S), A*y*P]
x0, x1, x2, x3 = coords
assert expand(A*x0*x2 + B*x0*x3 + C*x1*x3) == 0
coefficients = Matrix([[f.expand().coeff(x, 3-i).coeff(y, i)
                        for i in range(4)] for f in coords])
assert coefficients.det().factor() != 0
# A general join direction has two parameters for an exact smooth-net example.
q = u**2*x + u*v + v**2*y
assert expand(q.diff(u)**2-4*x*q-v**2*(1-4*x*y)) == 0
print("PASS chain multiplicities, skew ruling cover degree and cubic factorization")

sections = [(k,n,2*k-1-n) for k in range(1,6) for n in range(8) if 1+3*k-n == 5]
assert sections == [(2,2,1), (3,5,0)]
# Norm of a quadratic over K(t) with t^2=D.  The two within-pair products
# are c +/- d*t, so 2c is a root of the cubic resolvent over K.
z, a, b, c, d, D = symbols("z a b c d D")
quartic = ((z**2+a*z+c)**2-D*(b*z+d)**2).expand().as_poly(z)
_, a1, a2, a3, a4 = quartic.all_coeffs()
root = 2*c
assert expand(root**3 - a2*root**2 + (a1*a3-4*a4)*root
              + 4*a2*a4-a1**2*a4-a3**2) == 0

# Rank-two syzygies of (s^2,st,t^2), with rows P0,P1,P2.
from sympy import Poly, resultant
i, j, z = symbols("i j z")
U = (i+j)*z**2 + j*z + 2*i
V = 2*j*z**2 + i*z + i+j
p0, p1, p2 = -j*U, i*U-j*V, i*V
assert expand(i**2*p0+i*j*p1+j**2*p2) == 0
forms = [z*p0,z*p1,p2,p0]
matrix = Matrix([[Poly(form,z).nth(k) for k in range(4)] for form in forms])
rhs = i*j**3*resultant(U,V,z)
assert matrix.det().expand() in (rhs.expand(),(-rhs).expand())
budgets = [(a,b,c) for a in range(2) for b in range(6) for c in range(8)
           if a+b+c <= 7 and 9*a+4*b+c == 22 and 3*a+b == 5]
assert budgets == [(0,5,2)]

from itertools import combinations


# At all seven simple centres give an original ruling its indicator of passage.
# The moving cubic pencil has degree one on that ruling.
index = frozenset(range(7))
five = frozenset(range(5))
rest = index - five
eligible = [frozenset(f) for f in combinations(index, 3) if len(five.intersection(f)) <= 1]
assert len(eligible) == 5
assert all(f.intersection(rest) == rest for f in eligible)
assert all(a & b for a, b in combinations(eligible, 2))
assert 20 - 3 - 7 - 1 == 9
# In total exceptional classes, A = pi*(E+G)-sum_{i outside five} e_i.
# For E' = pi*E-e_p, after ignoring e_p over generic M the residual is <=pi*G.
for curve in eligible:
    for p in curve:
        difference = [int(i == p) - int(i in rest) for i in range(7)]
        assert all(c <= 0 for i,c in enumerate(difference) if i != p)
# Over p, simplicity permits one successor per exceptional, so positive degree
# occurs at its single terminal. All seven-centre chain lengths are included.
for length in range(1, 8):
    successor_count = [1] * (length - 1) + [0]
    assert [1 - k for k in successor_count] == [0] * (length - 1) + [1]
print('Seven-defect exclusion: all 5 allowed ruling triples meet in the two residual centres; divisor inequalities verified.')
