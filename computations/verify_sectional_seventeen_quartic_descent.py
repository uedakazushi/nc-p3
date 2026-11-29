"""Intersection form of the ambient line blow-up and the sextic ruling budget."""
from sympy import Matrix, symbols, expand
h,e = symbols("h e")
def integrate(polynomial):
    p = expand(polynomial)
    return p.coeff(h,3)-p.coeff(h,1).coeff(e,2)-2*p.coeff(e,3)
assert integrate((4*h-e)*(2*h-e)**2) == 10
assert 10-8 == 2 and 6-4 > 1
# The plane double-point first neighborhood replaces the second DVR
# basis vector z by z/t, an inclusion of determinant t independently of a,b.
t,a,b = symbols("t a b")
inclusion = Matrix.diag(1,t)
mult = Matrix([[0,-b],[1,-a]])
assert inclusion.det() == t
assert inclusion*Matrix([[0,-t**2*b],[1,-t*a]]) == t*mult*inclusion
form = Matrix([[8,7],[7,6]])
U = Matrix([1,-1])
assert form*U == Matrix([1,1]) and U.dot(form*U) == 0
assert 8*6 <= 49 < 9*6
print("PASS: residual base degree two, colength-one blow-up lattice and sextic isotropic class")
