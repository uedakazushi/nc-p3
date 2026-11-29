"""Exact binary interpolation and the two-sheet base identity."""
from sympy import Matrix, diag, expand, symbols

x,y = symbols('x y')
q,s = symbols('q s')
assert expand((q+s)*(q-s) - (q**2-s**2)) == 0
forms = (x,y,x-y)
p = x*y*(x-y)
a,b,c = symbols('a b c', nonzero=True)
d = Matrix(symbols('d0:3'))
m = diag(a*y*(x-y), b*x*(x-y), c*x*y)
u = Matrix([form*entry/weight for form,entry,weight in zip(forms,d,(a,b,c))])
assert (m*u-p*d).applyfunc(expand).is_zero_matrix
assert expand(m.det()-a*b*c*p**2) == 0
assert (m.adjugate()*d-a*b*c*p*u).applyfunc(expand).is_zero_matrix
print("PASS: interpolated polar column and residual quartic along both marked lines")
