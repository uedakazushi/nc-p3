"""Check the two ruled-lattice equalities and the adjoint-pencil exclusions."""
from fractions import Fraction
from sympy import symbols, expand
k,l,m,n = symbols("k l m n", nonzero=True)
# Intersection of pushforwards on a two-generator ruled lattice, one base
# contribution at a time (the exceptional intersection form is diagonal).
square = 2*l*(7+m*n)/k-(l/k)**2*(8+m*m)
assert expand(square-6-n*n-(14*l/k-8*(l/k)**2-6-(n-l*m/k)**2)) == 0
candidates = [(i,j) for i in range(2,5) for j in range(1,i)
              if 3*i <= 4*j and 8*(1-Fraction(1,i)) <= 6]
assert candidates == [(4,3)]
assert [e for e in range(-1,8) if e%2==0 and 1-2*e >= 0] == [0]
assert [(q,e) for q in range(1,5) for e in (0,2,4,6)
        if e >= 2*q and 4-e//2 != 1 and 3-e//2 != 1] == [(1,2)]
assert [i for i in range(1,8) if 3*i <= 8 and 2 <= i] == [2]
assert [i for i in range(1,8) if 3*i <= 4 and 1 <= i] == [1]
assert (8-7)%2 == 1
print("PASS: ruled-model square identity, positive-genus candidates and genus-two pencil obstruction")
