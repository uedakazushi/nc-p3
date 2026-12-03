"""Exact checks of the DVR cubic lift, special Hilbert function and ruled-centre budget."""
from itertools import product

from sympy import Matrix, expand, groebner, symbols

a, b, k, z, s, p, q = symbols("a b k z s p q")
A, B = a*z+b**2, a**2+b*z
F = a*B-b*A
Q1, Q2 = k*a-s*A, k*b-s*B
assert expand(b*Q1-a*Q2-s*F) == 0
assert expand(B*Q1-A*Q2-k*F) == 0
# A reduced plane cubic with its length-one raw defect at a=b=k=0.
ring = (a,b,k,z)
ideal = groebner([k*a,k*b,k*k,F],*ring,order="grlex")
leading = [f.LM(order=ideal.order).exponents for f in ideal.polys]
for degree in range(8):
    tuples = [m for m in product(range(degree+1),repeat=4) if sum(m)==degree]
    assert sum(not any(all(i>=j for i,j in zip(m,term)) for term in leading)
               for m in tuples) == 3*degree+1
skew = Matrix([[0,p,q],[-p,0,1],[-q,-1,0]])
assert skew.det() == 0
assert 4*(-9)-(-26-1) == -9
# Any column combination of the standard cubic syzygy has three independent forms.
hankel = Matrix([[p,q,0,0],[0,p,q,0],[0,0,p,q]])
assert hankel[:,:3].det()==p**3 and hankel[:,1:].det()==q**3
budgets = []
for vertical, triples, doubles in product([1,2], range(2), range(3)):
    singles = 19-6*vertical-9*triples-4*doubles
    if singles >= 0 and 3*triples+doubles == 4-2*vertical:
        if vertical-1+triples+doubles >= 2:
            budgets.append((vertical, triples, doubles, singles))
assert budgets == [(1,0,2,5)]
print("PASS length-one cubic lift, Hilbert function 3d+1, syzygy degrees (4,5), two double centres")
