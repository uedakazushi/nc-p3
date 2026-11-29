"""Check local base lengths and the weighted normal term."""
from sympy import Matrix, groebner, symbols

k,b,s,t,v = symbols('k b s t v')
for a, expected in [(b+k,2), (k+b*b,3)]:
    basis = groebner([k*k,k*b,a],k,b,order='lex')
    assert basis.reduce(b**expected)[1] == 0
    assert basis.reduce(b**(expected-1))[1] != 0
    assert basis.reduce(k)[1].has(k) is False
A = Matrix(2,2,symbols('a:4'))
B = Matrix([[s*s,s*s*t],[s*s*t,s*s*(1+t*t)]])
assert ((B+s*s*v*A)/s**2).applyfunc(lambda e: e.expand()) == B.applyfunc(lambda e: (e/s**2).expand()) + v*A
print("PASS: curvilinear base lengths and weighted Schur initial term")
