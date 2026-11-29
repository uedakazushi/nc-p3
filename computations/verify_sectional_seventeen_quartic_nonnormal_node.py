"""Exact lattice and degree bounds at a putative normal kernel node."""
from fractions import Fraction
from sympy import Matrix, Rational

gram = Matrix([[8,5],[5,2]])
mixed = Matrix([7,4])
projection = gram.inv()*mixed
assert projection == Matrix([Rational(2,3),Rational(1,3)])
assert (mixed.T*projection)[0]-4 == 2 == 4*Fraction(1,2)
for k,bound in [(1,Fraction(10,7)),(2,Fraction(2,5))]:
    assert (2*bound).__floor__()+k < 4
assert [m for m in (1,2,3) if 5-m>=4] == [1]
assert [r for r in (1,2) if r%3==1 and 2*r*(5-r)>=8] == [1]
print("PASS: four-curve saturation, cubic congruence, residue and ruling bounds")

# A fourth linear factor either adds one root or meets one of three simple roots.
for multiplicities in [(1,1,1,1), (2,1,1)]:
    assert sum(multiplicities) == 4
    assert all(0 < m < 3 for m in multiplicities)
