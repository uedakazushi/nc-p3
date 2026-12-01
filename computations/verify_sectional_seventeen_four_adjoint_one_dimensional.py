"""Check the plane-exchange involution and the separating rows at collisions."""
import sympy as sp

k,b = sp.symbols("k b")
d = (k+1)*b-k
dual_k,dual_b = 1/k,b/d
dual_d = (dual_k+1)*dual_b-dual_k
assert sp.cancel(dual_b/dual_d-b) == 0
assert sp.cancel((dual_k+1)*dual_b-2*dual_k + ((k+1)*b-2*k)/(k*d)) == 0
harmonic = 2*k/(k+1)
for row1, power in ((k+1,2),((k+1)*d,3)):
    expected = -2*k**power*(k+1)
    assert sp.cancel((-2*k*d*row1).subs(b,harmonic)-expected) == 0
print("The harmonic condition is invariant under exchange, and the two chosen rows stay independent.")
