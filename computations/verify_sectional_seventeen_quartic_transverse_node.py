"""Check the normal binary quadratic of the octic and its marked discriminant."""
from sympy import Matrix, expand, symbols

h, k, l = symbols("h k l")
# A generic symmetric matrix, kept separate from the two transverse coordinates.
u, v, w, x, y, z = symbols("u v w x y z")
matrix = Matrix([[u, v, w], [v, x, y], [w, y, z]])
a = Matrix(symbols("a0:3"))
d = Matrix(symbols("d0:3"))
def pair(left, form, right):
    return (left.T * form * right)[0]

adj = matrix.adjugate()
det = matrix.det()
normal = h*a+k*l*d
binary = (det*h*k-pair(normal,adj,normal)).as_poly(h,k)
aa = pair(a,adj,a)
ad = pair(a,adj,d)
dd = pair(d,adj,d)
assert expand(binary.coeff_monomial(h*k)-(det-2*l*ad)) == 0
assert expand(binary.coeff_monomial(h**2)+aa) == 0
assert expand(binary.coeff_monomial(k**2)+l**2*dd) == 0
assert expand(aa*dd-ad**2-det*pair(a.cross(d),matrix,a.cross(d))) == 0
mark = Matrix(symbols("m0:3"))
assert expand(pair(a.cross(d),mark*mark.T,a.cross(d))-mark.row_join(a).row_join(d).det()**2) == 0
# The Gram determinant of (L,H,Z) must be nonnegative by Hodge index.
curve_mult, surface_mult = symbols("curve_mult surface_mult")
gram = Matrix([[4,7,0],[7,8,curve_mult],[0,curve_mult,-surface_mult]])
assert expand(gram.det()-17*surface_mult+4*curve_mult**2) == 0
assert [(j,m) for j in (3,4) for m in (1,2,3,4)
        if 4*j*j <= 17*m and (m < 4 or (7-j)%4 == 0)] == [(3,3),(3,4)]
print("PASS: transverse discriminant, nonzero marked term, Hodge and projection bounds")
