"""Verify the intersection form of the two conjugate divisors and the conic budget."""
from sympy import Matrix, expand, symbols
n,m,c=symbols("n m c")
# Basis H,P,pullback(A_H),pullback(A_P).
g=Matrix([[8,7,36-m,24-c],[7,4,24-c,16-n],
          [36-m,24-c,2*(36-m),2*(24-c)],[24-c,16-n,2*(24-c),2*(16-n)]])
dif=Matrix([[2,0],[0,2],[-1,0],[0,-1]])
assert -(dif.T*g*dif)/2 == Matrix([[20-m,10-c],[10-c,8-n]])
assert 24-7-6==11
assert 4*20<10**2
assert [(r,t) for r in (1,2) for t in range(1,7) if r*t<=2]==[(1,1),(1,2),(2,1)]
print("PASS: anti-invariant Gram matrix, exceptional budget and exclusion of conic direction support")
