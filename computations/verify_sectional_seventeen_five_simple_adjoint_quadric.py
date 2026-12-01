"""Check the intersection bounds for the adjoint quadric of a five-simple cubic."""
from fractions import Fraction

jj, jp, pp = 13, 7, 3
assert jj-2*jp+pp == 2 and jj-jp == 6
assert pp - Fraction(jp**2,jj) == -Fraction(10,13)
assert Fraction(4,jj) < 1 and 2 < Fraction(36,jj) < 3
assert [(n,degree) for n in range(3,7) for degree in range(2,7)
        if n*degree == jj-jp] == [(3,2)]
assert 8-pp == 5 and 9*2-10 == 8
print("Adjoint square two, no orthogonal (-1)-curve, and the ten-centre formula verified.")
