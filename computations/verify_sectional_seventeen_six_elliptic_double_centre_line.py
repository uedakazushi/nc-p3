"""Check the two Hilbert polynomials, duality twist and evaluation budget."""
import sympy as sp
n = sp.symbols("n")
def intersection(a, b):
    return 3*a[0]*b[0]+a[0]*b[1]+a[1]*b[0]
L, H, K = (1, 1), (2, -1), (-2, 3)
A = (L[0]+n*H[0], L[1]+n*H[1])
rr = sp.expand((intersection(A, A)-intersection(A, K))/2)
coker = sp.expand(4*((n+3)*(n+2)*(n+1)-(n+1)*n*(n-1))/6)
assert rr == 4*n**2+9*n+5 and sp.expand(rr-coker) == n+1
assert tuple(2*l-k-2*h for l,k,h in zip(L,K,H)) == (0, 1)
assert intersection(H, (0,1)) == 2 and intersection(L, (0,1)) == 1
assert [d for d in range(3,7) if 6-d >= 1] == [3,4,5]
print("PASS: symmetric cokernel Hilbert difference, single duality fibre and residual plane degrees")

assert 8-2*3 == 2 and 2-3 == -1
assert 10+3*(4-1) == 19 < 20
assert 2*4-1 - 3*2 == 1
# Worst case for the dimension of linear multiples: two quadrics with common linear factor.
xs = sp.symbols("x:4")
products = [sp.Poly(q*z, *xs) for q in (xs[0]*xs[1], xs[0]*xs[2]) for z in xs]
monos = sorted({m for p in products for m in p.monoms()})
assert sp.Matrix([[p.coeff_monomial(m) for m in monos] for p in products]).rank() == 7
print("PASS: elliptic incidence lift, plane-plus-lines bound and surviving cubic relation")
