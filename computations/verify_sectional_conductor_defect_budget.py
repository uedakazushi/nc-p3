"""Check the integral degree ledger and the cyclic length-four conductor algebra."""
from sympy import Matrix, Poly, symbols

possible = set()
for d in range(18):
    for ell in range(5, 25-d):
        defect = 24-ell-d
        if defect > 0 and 2*defect+1 > 21-d:
            continue
        possible.add((d, ell))
assert not any(ell == 5 for d,ell in possible)
assert {d for d,ell in possible if ell == 6} == {16,17}
assert {ell for d,ell in possible if d == 17} == {6,7}
assert 2*2+1+1 == 6 and 6+3 > 8
assert 21-17-3 == 1 and 2*6-4 == 8
t = symbols("t")
# Both nonreduced and split conductors, including mixed branch partitions.
for polynomial in (t**4, t**3*(t-1), t**2*(t-1)**2, t**2*(t-1)*(t-2), t*(t-1)*(t-2)*(t-3)):
    modulus = Poly(polynomial,t)
    def product_trace(n):
        return Poly(t**n,t).rem(modulus).nth(3)
    pairing = Matrix(4,4,lambda i,j:product_trace(i+j))
    assert pairing.det() != 0 and pairing[:2,:2] == Matrix.zeros(2)
    assert pairing[:2,:].rank() == 2
print("PASS: defect and genus budgets; self-dual length-two subspaces in every quartic fiber partition")
