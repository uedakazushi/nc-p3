"""Intersection arithmetic on the two quadric models and the split normal cone."""
from sympy import Matrix, expand, symbols

for gram, h, g, ell in [
    (Matrix([[0,1],[1,0]]), [1,4], [1,1], [1,3]),
    (Matrix([[-2,1],[1,0]]), [1,5], [1,2], [1,4]),
]:
    h,g,ell = map(Matrix, [h,g,ell])
    assert (g.T*gram*ell)[0] == 4
    assert (h.T*gram*ell)[0] == 7
    assert (ell.T*gram*ell)[0]-4 == 2 < 4
a,b,c,d,f = symbols("a b c d f")
assert expand((f*(a*d+b*c))**2-4*(f*a*c)*(f*b*d)-(f*(a*d-b*c))**2) == 0
print("PASS: kernel base-point budget on both quadrics and split discriminant")
